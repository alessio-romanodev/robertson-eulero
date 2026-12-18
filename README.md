# Il problema di Robertson: Eulero esplicito vs Eulero implicito

Progetto n. 7 per il corso di Laboratorio di Calcolo per Chimica, a.a. 2026/2027.

Il sistema di Robertson descrive tre reazioni con costanti cinetiche molto diverse fra loro:

| Reazione       | Costante    |
|----------------|-------------|
| A → B          | k1 = 0.04   |
| B + B → B + C  | k2 = 3·10⁷  |
| B + C → A + C  | k3 = 10⁴    |

Lo risolviamo con y(0) = (1, 0, 0) su [0, 40].

- **Eulero esplicito:** è stabile solo per h < 2/|λ| ≈ 5.9·10⁻⁴, perché il sistema è *stiff*.
- **Eulero implicito:** a ogni passo risolviamo il sistema non lineare con il metodo di Newton e resta stabile per qualsiasi h.

## Contenuto

| Cartella         | Cosa c'è |
|------------------|----------|
| `codice/`        | `robertson.py` (numpy + matplotlib), che salva i grafici in `codice/figure/` |
| `presentazione/` | La presentazione PowerPoint (16 slide) |
| `dispensa/`      | La dispensa LaTeX completa e la versione breve, ciascuna in `.tex` e `.pdf` |

## Come eseguirlo

**Windows:** doppio clic su `codice/avvia_windows.bat`. Lo script installa Python se serve, poi numpy e matplotlib, e avvia il programma.

**macOS / Linux:**

```bash
cd codice
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
python robertson.py
```

Per compilare le dispense: `tectonic -X compile dispensa/dispensa_robertson.tex`
