"""
Progetto n. 7 - Il problema di Robertson
Laboratorio di Calcolo per Chimica, a.a. 2026/2027

Risolviamo il sistema di equazioni differenziali

    y1' = -k1*y1 + k3*y2*y3
    y2' =  k1*y1 - k2*y2^2 - k3*y2*y3
    y3' =  k2*y2^2

con y(0) = (1, 0, 0) nell'intervallo [0, 40], usando
il metodo di Eulero esplicito e il metodo di Eulero implicito.

I grafici vengono salvati nella cartella "figure" (in PDF e in PNG).
"""

import os
import time

import numpy as np
import matplotlib.pyplot as plt


# ============================================================
# 1. DATI DEL PROBLEMA
# ============================================================
k1 = 0.04
k2 = 3e7
k3 = 1e4

y0 = np.array([1.0, 0.0, 0.0])   # concentrazioni iniziali di A, B, C
T = 40.0                         # tempo finale

cartella = os.path.join(os.path.dirname(__file__), "figure")
os.makedirs(cartella, exist_ok=True)


def f(y):
    """Velocita' di variazione delle concentrazioni (legge di azione di massa)."""
    y1, y2, y3 = y
    dy1 = -k1 * y1 + k3 * y2 * y3
    dy2 = k1 * y1 - k2 * y2**2 - k3 * y2 * y3
    dy3 = k2 * y2**2
    return np.array([dy1, dy2, dy3])


def jacobiana(y):
    """Matrice delle derivate parziali di f (serve al metodo di Newton)."""
    y1, y2, y3 = y
    return np.array([
        [-k1, k3 * y3, k3 * y2],
        [k1, -2 * k2 * y2 - k3 * y3, -k3 * y2],
        [0, 2 * k2 * y2, 0],
    ])


# ============================================================
# 2. METODI NUMERICI
# ============================================================
def eulero_esplicito(h):
    """y_{n+1} = y_n + h * f(y_n)"""
    N = round(T / h)
    t = np.linspace(0, T, N + 1)
    y = np.zeros((N + 1, 3))
    y[0] = y0

    for n in range(N):
        y[n + 1] = y[n] + h * f(y[n])

        # le concentrazioni vere restano tra 0 e 1: se le superiamo,
        # il metodo e' diventato instabile e ci fermiamo
        if np.max(np.abs(y[n + 1])) > 1:
            print(f"   Eulero esplicito con h = {h}: DIVERGE a t = {t[n + 1]:.2f}")
            return t[: n + 2], y[: n + 2]

    return t, y


def eulero_implicito(h):
    """
    y_{n+1} = y_n + h * f(y_{n+1})

    y_{n+1} compare da entrambe le parti: a ogni passo risolviamo
    il sistema non lineare  G(z) = z - y_n - h*f(z) = 0  con Newton.
    """
    N = round(T / h)
    t = np.linspace(0, T, N + 1)
    y = np.zeros((N + 1, 3))
    y[0] = y0
    iterazioni_newton = 0

    for n in range(N):
        z = y[n]                                   # punto di partenza di Newton
        for k in range(20):
            G = z - y[n] - h * f(z)
            A = np.eye(3) - h * jacobiana(z)       # Jacobiana di G
            dz = np.linalg.solve(A, -G)
            z = z + dz
            iterazioni_newton += 1
            if np.max(np.abs(dz)) < 1e-12:         # correzione trascurabile: fine
                break
        y[n + 1] = z

    return t, y, iterazioni_newton


def runge_kutta_4(h):
    """
    Metodo di ordine 4, usato SOLO per avere una soluzione
    di riferimento molto precisa con cui calcolare gli errori
    (il problema non ha una soluzione esatta).
    """
    N = round(T / h)
    t = np.linspace(0, T, N + 1)
    y = np.zeros((N + 1, 3))
    y[0] = y0
    for n in range(N):
        K1 = f(y[n])
        K2 = f(y[n] + h / 2 * K1)
        K3 = f(y[n] + h / 2 * K2)
        K4 = f(y[n] + h * K3)
        y[n + 1] = y[n] + h / 6 * (K1 + 2 * K2 + 2 * K3 + K4)
    return t, y


def errore(y_finale, y_riferimento):
    """Errore relativo in t = 40 (il peggiore tra le tre specie)."""
    return np.max(np.abs(y_finale - y_riferimento) / y_riferimento)


def salva(nome):
    plt.tight_layout()
    plt.savefig(os.path.join(cartella, nome + ".pdf"))
    plt.savefig(os.path.join(cartella, nome + ".png"), dpi=200)
    plt.close()


plt.rcParams.update({"font.size": 11, "axes.grid": True, "grid.alpha": 0.3})


# ============================================================
# 3. SOLUZIONE DI RIFERIMENTO
# ============================================================
print("1) Soluzione di riferimento (Runge-Kutta 4, h = 1e-4)")
t_rif, y_rif = runge_kutta_4(1e-4)
y_rif_40 = y_rif[-1]
print("   y(40) =", y_rif_40, "\n")


# ============================================================
# 4. STIFFNESS: autovalori della Jacobiana lungo la soluzione
# ============================================================
# Gli autovalori della Jacobiana sono le "velocita'" con cui il sistema
# reagisce. Uno e' sempre 0 (conservazione della massa), uno e' piccolo
# (dinamica lenta), uno e' grande (dinamica veloce).
t_campioni = t_rif[100::1000]
lambda_lenta, lambda_veloce = [], []
for y in y_rif[100::1000]:
    autovalori = np.sort(np.abs(np.linalg.eigvals(jacobiana(y))))   # [0, piccolo, grande]
    lambda_lenta.append(autovalori[1])
    lambda_veloce.append(autovalori[2])

h_limite = 2 / max(lambda_veloce)
print("2) Stiffness")
print(f"   |lambda| piu' grande = {max(lambda_veloce):.0f}")
print(f"   Eulero esplicito e' stabile solo se h < 2/|lambda| = {h_limite:.1e}\n")

fig, ax = plt.subplots(1, 2, figsize=(11, 4))
ax[0].semilogy(t_campioni, lambda_veloce, label="dinamica veloce")
ax[0].semilogy(t_campioni, lambda_lenta, label="dinamica lenta")
ax[0].set_xlabel("t")
ax[0].set_ylabel("|autovalore|")
ax[0].set_title("Autovalori della Jacobiana")
ax[0].legend()
ax[1].semilogy(t_campioni, np.array(lambda_veloce) / np.array(lambda_lenta))
ax[1].set_xlabel("t")
ax[1].set_title("Rapporto veloce / lenta")
salva("01_stiffness")


# ============================================================
# 5. SOLUZIONE CON I DUE METODI
# ============================================================
print("3) Soluzione con i due metodi")
t_esp, y_esp = eulero_esplicito(5e-4)
t_imp, y_imp, _ = eulero_implicito(0.01)
print("   Eulero esplicito  (h = 5e-4): y(40) =", y_esp[-1])
print("   Eulero implicito  (h = 0.01): y(40) =", y_imp[-1], "\n")

punti = np.unique(np.geomspace(1, len(t_imp) - 1, 25).astype(int))  # pochi punti, ben distribuiti

fig, ax = plt.subplots(1, 2, figsize=(11, 4))
ax[0].semilogx(t_esp[1:], y_esp[1:, 0], "C0", label="A, esplicito")
ax[0].semilogx(t_imp[punti], y_imp[punti, 0], "C0o", mfc="none", label="A, implicito")
ax[0].semilogx(t_esp[1:], y_esp[1:, 2], "C1", label="C, esplicito")
ax[0].semilogx(t_imp[punti], y_imp[punti, 2], "C1o", mfc="none", label="C, implicito")
ax[0].set_xlabel("t (scala logaritmica)")
ax[0].set_ylabel("concentrazione")
ax[0].set_title("Specie A e C")
ax[0].legend()
ax[1].semilogx(t_esp[1:], y_esp[1:, 1], "C2", label="B, esplicito")
ax[1].semilogx(t_imp[punti], y_imp[punti, 1], "C2o", mfc="none", label="B, implicito")
ax[1].set_xlabel("t (scala logaritmica)")
ax[1].set_title("Specie B (concentrazione ~ $10^{-5}$)")
ax[1].legend()
salva("02_soluzione")


# ============================================================
# 6. EULERO ESPLICITO CON PASSI DIVERSI: INSTABILITA'
# ============================================================
print("4) Eulero esplicito con passi diversi")
plt.figure(figsize=(7, 4.5))
for h in [2e-3, 1e-3, 5e-4]:
    t, y = eulero_esplicito(h)
    plt.semilogy(t, np.abs(y[:, 1]), label=f"h = {h}")
plt.xlim(0, T)
plt.xlabel("t")
plt.ylabel("|$y_2$|  (scala logaritmica)")
plt.title(f"Eulero esplicito: stabile solo se h < {h_limite:.1e}")
plt.legend()
salva("03_instabilita_esplicito")
print()


# ============================================================
# 7. EULERO IMPLICITO CON PASSI GRANDI
# ============================================================
plt.figure(figsize=(7, 4.5))
plt.semilogx(t_rif[1:], y_rif[1:, 0], "k", lw=2, label="riferimento")
for h in [4, 1, 0.1]:
    t, y, _ = eulero_implicito(h)
    plt.semilogx(t[1:], y[1:, 0], "o--", ms=3, label=f"Eulero implicito, h = {h}")
plt.xlabel("t (scala logaritmica)")
plt.ylabel("$y_1$")
plt.title("Eulero implicito: stabile anche con passi grandi")
plt.legend()
salva("04_implicito_passi_grandi")


# ============================================================
# 8. ORDINE DI CONVERGENZA
# ============================================================
print("5) Ordine di convergenza (errore relativo in t = 40)")
passi_esp = [5e-4, 2.5e-4, 1.25e-4, 6.25e-5]
passi_imp = [1, 0.5, 0.25, 0.125, 0.0625, 0.03125]

errori_esp = [errore(eulero_esplicito(h)[1][-1], y_rif_40) for h in passi_esp]
errori_imp = [errore(eulero_implicito(h)[1][-1], y_rif_40) for h in passi_imp]

# dimezzando h l'errore si dimezza  ->  ordine p = log2(e_vecchio / e_nuovo) = 1
for nome, passi, errori in [("Eulero esplicito", passi_esp, errori_esp),
                            ("Eulero implicito", passi_imp, errori_imp)]:
    print("  ", nome)
    for i in range(len(passi)):
        riga = f"     h = {passi[i]:<9} errore = {errori[i]:.2e}"
        if i > 0:
            riga += f"   ordine p = {np.log2(errori[i - 1] / errori[i]):.2f}"
        print(riga)
print()

plt.figure(figsize=(7, 4.5))
plt.loglog(passi_esp, errori_esp, "o-", label="Eulero esplicito")
plt.loglog(passi_imp, errori_imp, "s-", label="Eulero implicito")
h_retta = np.array([passi_esp[-1], passi_imp[0]])
plt.loglog(h_retta, errori_imp[0] * h_retta / passi_imp[0], "k--", label="pendenza 1")
plt.axvline(h_limite, color="r", ls=":", label="limite di stabilita' (esplicito)")
plt.xlabel("passo h")
plt.ylabel("errore relativo in t = 40")
plt.title("Ordine di convergenza")
plt.legend()
salva("05_convergenza")


# ============================================================
# 9. COSTO COMPUTAZIONALE
# ============================================================
print("6) Costo computazionale")
inizio = time.time()
t, y = eulero_esplicito(5e-4)
durata = time.time() - inizio
print(f"   Eulero esplicito h = 5e-4: {len(t) - 1:6d} passi, {durata:.3f} s, "
      f"errore = {errore(y[-1], y_rif_40):.1e}")

for h in [1, 0.1, 0.01]:
    inizio = time.time()
    t, y, iterazioni = eulero_implicito(h)
    durata = time.time() - inizio
    print(f"   Eulero implicito h = {h:<5}: {len(t) - 1:6d} passi, {durata:.3f} s, "
          f"errore = {errore(y[-1], y_rif_40):.1e}, "
          f"Newton: {iterazioni / (len(t) - 1):.1f} iterazioni per passo")
print()


# ============================================================
# 10. CONSERVAZIONE DELLA MASSA: y1 + y2 + y3 = 1
# ============================================================
plt.figure(figsize=(7, 4.5))
plt.plot(t_esp, y_esp.sum(axis=1) - 1, label="Eulero esplicito, h = 5e-4")
plt.plot(t_imp, y_imp.sum(axis=1) - 1, label="Eulero implicito, h = 0.01")
plt.xlabel("t")
plt.ylabel("$y_1 + y_2 + y_3 - 1$")
plt.title("Conservazione della massa")
plt.legend()
salva("06_conservazione_massa")

print("Grafici salvati in:", cartella)
