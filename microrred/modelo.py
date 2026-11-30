"""
Problema biobjetivo de planeación de la microrred para NSGA-II (pymoo).
Proyecto Final — Grupo 3:
  - f1: minimización de costo total [COP] con tarifa horaria por franjas C_t^EG
  - f2: minimización de emisiones anuales [kg CO2e/año]
"""
import numpy as np
from pymoo.core.crossover import Crossover
from pymoo.core.mutation import Mutation
from pymoo.core.problem import Problem
from pymoo.core.repair import Repair
from pymoo.core.sampling import Sampling
from pymoo.operators.crossover.sbx import cross_sbx
from pymoo.operators.mutation.pm import mut_pm


class Indices:
    def __init__(self, T):
        self.T = T
        self.cap = slice(0, 3)
        self.pch = slice(3, 3 + T)
        self.pdis = slice(3 + T, 3 + 2 * T)
        self.xch = slice(3 + 2 * T, 3 + 3 * T)
        self.xdis = slice(3 + 3 * T, 3 + 4 * T)
        self.xnc = slice(3 + 4 * T, 3 + 5 * T)
        self.n_cont = 3 + 2 * T
        self.n_var = 3 + 5 * T


class Microrred(Problem):
    def __init__(self, serie, p):
        self.s, self.p = serie, p
        self.ix = Indices(serie.T)
        xl = np.zeros(self.ix.n_var)
        xu = np.ones(self.ix.n_var)
        xu[0:3] = [p["Cap_PV_max"], p["Cap_WT_max"], p["Cap_BSS_max"]]
        super().__init__(n_var=self.ix.n_var, n_obj=2, n_ieq_constr=3, xl=xl, xu=xu)

        self.k_PV = serie.eta_G * serie.eta_T * p["eta_PE_PV"]
        self.k_WT = serie.eta_v * p["eta_PE_WT"]
        self.E_dem = np.sum(serie.peso * (serie.D_C + serie.D_NC)) * p["dt"]

        # Referencias para normalización interna (f1: presupuesto + 100% red; f2: 100% red)
        c_red = np.sum(serie.peso * serie.descuento * (serie.D_C + serie.D_NC) * serie.C_EG) * p["dt"]
        self.f1_max = p["presupuesto"] + c_red
        self.f2_max = np.sum(serie.peso * (serie.D_C + serie.D_NC) * serie.EF_EG) * p["dt"]

    def simular(self, X):
        """Devuelve un diccionario con todos los términos del modelo para cada individuo."""
        s, p, ix = self.s, self.p, self.ix
        Cap_PV, Cap_WT, Cap_BSS = X[:, 0:1], X[:, 1:2], X[:, 2:3]
        xch, xdis, xnc = X[:, ix.xch], X[:, ix.xdis], X[:, ix.xnc]
        P_ch = X[:, ix.pch] * p["c_rate_ch"] * Cap_BSS * xch
        P_dis = X[:, ix.pdis] * p["c_rate_dis"] * Cap_BSS * xdis

        P_PV = Cap_PV * self.k_PV                       # P_t^PV  [kW]
        P_WT = Cap_WT * self.k_WT                       # P_t^WT  [kW]
        D_NC = s.D_NC * xnc                             # P_t^D,NC · x_t^NC

        # Balance: P_PV + P_WT + P_EG·A + P_dis - D_C - D_NC·x_NC - P_ch = 0
        residuo = s.D_C + D_NC + P_ch - P_PV - P_WT - P_dis
        P_EG = residuo * s.A
        desbalance_isla = np.abs(residuo) * (1 - s.A)
        desbalance_isla[desbalance_isla < 1e-6] = 0.0

        # Inversión
        C_inv = (Cap_PV * p["C_PV"] + Cap_WT * p["C_WT"] + Cap_BSS * p["C_BSS"]).ravel()

        # Ecuación (4) modificada: Operación con tarifa horaria por franjas C_t^EG
        C_t = (P_EG * s.C_EG + P_PV * p["Com_PV"] + P_WT * p["Com_WT"]
               + P_ch * p["Com_BSS_ch"] + P_dis * p["Com_BSS_dis"]
               + s.D_NC * (1 - xnc) * p["C_ENS"]) * p["dt"]
        C_om = np.sum(C_t * s.descuento * s.peso, axis=1)

        # Ecuación (5) nueva: Emisiones anuales totales [kg CO2e/año] (sin descuento)
        P_EG_compra = np.maximum(0.0, P_EG)
        E_t = (P_EG_compra * s.EF_EG + P_PV * p["EF_PV"] + P_WT * p["EF_WT"]
               + P_dis * p["EF_BSS_dis"]) * p["dt"]
        f2 = np.sum(E_t * s.peso, axis=1)

        # Límite de intercambio con la red (escenario regulatorio)
        if p["venta"]:
            viol_red = np.maximum(0.0, np.abs(P_EG) - p["P_EG_max"])
        else:
            viol_red = np.maximum(0.0, -P_EG)

        return dict(Cap_PV=Cap_PV.ravel(), Cap_WT=Cap_WT.ravel(), Cap_BSS=Cap_BSS.ravel(),
                    P_PV=P_PV, P_WT=P_WT, P_ch=P_ch, P_dis=P_dis, P_EG=P_EG,
                    P_EG_compra=P_EG_compra, E_t=E_t,
                    D_NC_atendida=D_NC, residuo=residuo, desbalance_isla=desbalance_isla,
                    viol_red=viol_red, C_inv=C_inv, C_om=C_om,
                    f1=C_inv + C_om, f2=f2)

    def _evaluate(self, X, out, *args, **kwargs):
        r = self.simular(X)
        s, p = self.s, self.p
        out["F"] = np.column_stack([r["f1"], r["f2"]])           # min [f1, f2]
        out["G"] = np.column_stack([
            (r["C_inv"] - p["presupuesto"]) / p["presupuesto"],
            np.sum(r["viol_red"] * s.peso, axis=1) * p["dt"] / self.E_dem,
            np.sum(r["desbalance_isla"] * s.peso, axis=1) * p["dt"] / self.E_dem,
        ])

    def normalizar(self, F):
        """Espacio normalizado (ambos objetivos a minimizar)."""
        return np.column_stack([F[:, 0] / self.f1_max, F[:, 1] / self.f2_max])


class ReparacionBSS(Repair):
    def _do(self, problem, X, **kwargs):
        p, s, ix = problem.p, problem.s, problem.ix
        X = X.copy()
        for sl in (ix.xch, ix.xdis, ix.xnc):
            X[:, sl] = np.round(np.clip(X[:, sl], 0, 1))

        ambas = (X[:, ix.xch] == 1) & (X[:, ix.xdis] == 1)
        gana_carga = X[:, ix.pch] >= X[:, ix.pdis]
        X[:, ix.xdis][ambas & gana_carga] = 0
        X[:, ix.xch][ambas & ~gana_carga] = 0

        Cap = X[:, 2]
        eta, dt = p["eta_PE_BSS"], p["dt"]
        E_min, E_max = p["SOC_min"] * Cap, p["SOC_max"] * Cap
        Pch_lim, Pdis_lim = p["c_rate_ch"] * Cap, p["c_rate_dis"] * Cap
        con_bss = Cap > 1e-9
        E = np.zeros(len(X))
        o_ch, o_dis = ix.pch.start, ix.pdis.start
        o_xch, o_xdis = ix.xch.start, ix.xdis.start
        for t in range(ix.T):
            if s.reinicio[t]:
                E = p["SOC_0"] * Cap
            P_ch = X[:, o_ch + t] * Pch_lim * X[:, o_xch + t]
            P_dis = X[:, o_dis + t] * Pdis_lim * X[:, o_xdis + t]
            Pch_disp = np.minimum(Pch_lim, np.maximum(0.0, (E_max - E) / (dt * eta)))
            Pdis_disp = np.minimum(Pdis_lim, np.maximum(0.0, (E - E_min) * eta / dt))
            P_ch = np.minimum(P_ch, Pch_disp)
            P_dis = np.minimum(P_dis, Pdis_disp)

            if s.A[t] == 0:
                gen = X[:, 0] * problem.k_PV[t] + X[:, 1] * problem.k_WT[t]
                xnc = X[:, ix.xnc.start + t]
                R = s.D_C[t] + s.D_NC[t] * xnc - gen
                deshacer = (R > Pdis_disp + 1e-9) & (xnc == 1)
                xnc = np.where(deshacer, 0.0, xnc)
                conectar = (-R > Pch_disp + 1e-9) & (xnc == 0)
                xnc = np.where(conectar, 1.0, xnc)
                X[:, ix.xnc.start + t] = xnc
                R = s.D_C[t] + s.D_NC[t] * xnc - gen
                P_dis = np.clip(R, 0.0, Pdis_disp)
                P_ch = np.clip(-R, 0.0, Pch_disp)
                X[:, o_xdis + t] = (P_dis > 0).astype(float)
                X[:, o_xch + t] = (P_ch > 0).astype(float)
            m_ch = con_bss & (X[:, o_xch + t] == 1)
            m_dis = con_bss & (X[:, o_xdis + t] == 1)
            X[m_ch, o_ch + t] = P_ch[m_ch] / Pch_lim[m_ch]
            X[m_dis, o_dis + t] = P_dis[m_dis] / Pdis_lim[m_dis]
            E = E + P_ch * dt * eta - P_dis * dt / eta
        return X


def trayectoria_soc(problem, x):
    """E_t^BSS [kWh] de un individuo ya reparado."""
    p, s, ix = problem.p, problem.s, problem.ix
    r = problem.simular(x[None, :])
    E, out = 0.0, np.zeros(ix.T)
    for t in range(ix.T):
        if s.reinicio[t]:
            E = p["SOC_0"] * x[2]
        E = E + r["P_ch"][0, t] * p["dt"] * p["eta_PE_BSS"] - r["P_dis"][0, t] * p["dt"] / p["eta_PE_BSS"]
        out[t] = E
    return out


class Muestreo(Sampling):
    def _do(self, problem, n_samples, random_state=None, **kwargs):
        ix, p = problem.ix, problem.p
        X = random_state.random((n_samples, ix.n_var))
        X[:, 0:3] *= problem.xu[0:3]
        X[:, ix.xch] = random_state.random((n_samples, ix.T)) < 0.5
        X[:, ix.xdis] = random_state.random((n_samples, ix.T)) < 0.5
        X[:, ix.xnc] = random_state.random((n_samples, ix.T)) < p["p_xnc_inicial"]
        return X


class CruceMixto(Crossover):
    def __init__(self, eta, prob):
        super().__init__(2, 2, prob=prob)
        self.eta = eta

    def _do(self, problem, X, random_state=None, **kwargs):
        nc = problem.ix.n_cont
        _, n_m, _ = X.shape
        Y = X.astype(float).copy()
        eta = np.full((n_m, 1), self.eta)
        Y[:, :, :nc] = cross_sbx(X[:, :, :nc].astype(float), problem.xl[:nc], problem.xu[:nc],
                                 eta, np.full((n_m, 1), 0.5), np.full((n_m, 1), 0.5),
                                 random_state=random_state)
        M = random_state.random((n_m, X.shape[2] - nc)) < 0.5
        a, b = X[0, :, nc:], X[1, :, nc:]
        Y[0, :, nc:] = np.where(M, b, a)
        Y[1, :, nc:] = np.where(M, a, b)
        return Y


class MutacionMixta(Mutation):
    def __init__(self, eta, prob_cont=None, prob_bin=None, prob_cap=1/3):
        super().__init__(prob=1.0)
        self.eta, self.prob_cont, self.prob_bin, self.prob_cap = eta, prob_cont, prob_bin, prob_cap

    def _do(self, problem, X, random_state=None, **kwargs):
        ix = problem.ix
        nc, nb = ix.n_cont, ix.n_var - ix.n_cont
        pc = self.prob_cont if self.prob_cont is not None else 1.0 / (nc - 3)
        pb = self.prob_bin if self.prob_bin is not None else 1.0 / nb
        Y = X.astype(float).copy()
        n = len(X)
        Y[:, :3] = mut_pm(Y[:, :3], problem.xl[:3], problem.xu[:3],
                          np.full(n, self.eta), np.full(n, self.prob_cap), at_least_once=False,
                          random_state=random_state)
        Y[:, 3:nc] = mut_pm(Y[:, 3:nc], problem.xl[3:nc], problem.xu[3:nc],
                            np.full(n, self.eta), np.full(n, pc), at_least_once=False,
                            random_state=random_state)
        flip = random_state.random((n, nb)) < pb
        Y[:, nc:] = np.where(flip, 1 - Y[:, nc:], Y[:, nc:])
        return Y