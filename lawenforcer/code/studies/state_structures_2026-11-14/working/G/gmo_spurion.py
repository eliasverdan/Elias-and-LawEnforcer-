# Agent G: first-order "majorant spurion" (54 of SO(10): traceless part of DeWitt metric relative to the majorant)
# T = sum_{A,C} s_A M_AC^2 with s = +4 on the 6, -6 on the 4  ==  10 (C6 - C4) - 2 C10 (derived). Values on Sym^2(16).
import numpy as np
exec(open("spin64_stab.py").read().split("# ---- fixed subspace")[0].replace("print(", "(lambda *a, **k: None)("))
def act(X, x): return X @ x + x @ X.T
def Cop(pairs, x): return -sum(act(M2, act(M2, x)) for M2 in [r16(M[p]) for p in pairs])
P6 = [p for p in M if p[0] < 6 and p[1] < 6]; P4 = [p for p in M if p[0] >= 6]; Pall = list(M)
def T(x): return 10*(Cop(P6, x) - Cop(P4, x)) - 2*Cop(Pall, x)
def val(op, x): return np.real(np.vdot(x, op(x))/np.vdot(x, x))
# normalisation: C10 on the vector-type (10) and on 126 pieces inside Sym^2(16)
L = sec[1.0]; lL = [u for q, u in L if abs(q[0]-1.5) < 1e-6]; qL = [u for q, u in L if abs(q[0]+0.5) < 1e-6]
# LR bilinears: colour singlet vs adjoint, using R-sector colour basis (qu/qd/lu/ld) and L-sector weight vectors
def C10(x): return val(lambda y: Cop(Pall, y), x)
tests = {"D5 (10,1,3)": D5, "null sextet (R)": sext_null, "Sp(4) sextet (R)": sext_sp4, "spread (R)": spread_rand}
for k, x in tests.items():
    print(f"{k:22s} C10 = {C10(x):7.3f}  C6 = {val(lambda y: Cop(P6,y), x):6.3f}  C4 = {val(lambda y: Cop(P4,y), x):6.3f}  T = {val(T, x):8.3f}")
# full spectrum of T and C10 on Sym^2(16)
symb = []
for a in range(16):
    for b in range(a, 16):
        E = np.zeros((16,16), complex); E[a,b] = 1; E[b,a] = 1; symb.append(E/np.linalg.norm(E))
SB = np.array([e.flatten() for e in symb]).T
def mat(op): return np.array([SB.conj().T @ op(e).flatten() for e in symb]).T
Tm = mat(T); Cm = mat(lambda y: Cop(Pall, y)); C6m = mat(lambda y: Cop(P6, y)); C4m = mat(lambda y: Cop(P4, y))
w, V = np.linalg.eigh(Cm + 1e-3*C6m + 1e-5*C4m)
rows = {}
for i in range(len(w)):
    v = V[:, i]
    key = tuple(np.round([np.real(np.vdot(v, A @ v)) for A in (Cm, C6m, C4m, Tm)], 3))
    rows[key] = rows.get(key, 0) + 1
print("(C10, C6, C4, T): multiplicity")
for k in sorted(rows): print(" ", k, rows[k])
