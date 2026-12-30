# Choosing the switching threshold in K-mixed redundancy: code and results
Code, input data and results of the manuscript "Choosing the switching threshold in K-mixed redundancy: the roles of switch repair and service interruption".

Python 3.13; `pip install -r requirements.txt` (python-docx, lxml and latex2mathml are not needed for the calculations).

## Folders
- `code/`: models and experiments. Run every script from this folder.
- `results/`: stored results (JSON and text). `SUMMARY.md` explains them. Running a script overwrites its file.
- `figures/`: scripts and files of the figures. Run every script from this folder.

## Which script gives what
| Item in the paper | Script | Result file |
|---|---|---|
| Subsystem model, Eqs. (1) and (2) | `model.py`; k-out-of-n version `chain_k.py` | |
| Checks of Theorems 1 and 2, Eq. (13) (Section 6.1) | `e0_theory.py a`, `b`, `c`; `e10_interrupt.py a` to `d` (`c`: Fig. 3b); `e5_never.py 1`, `2`; `e9_generalK.py` | `theory_*.json`, `interrupt_*.json`, `never*.txt`, `generalK.txt` |
| Checks for k from 2 to 8, Eq. (16) | `e13_pool.py t`, `r` | `pool_t.json`, `pool_r.json` |
| Table 3 (repair time) | `e7_repairtime.py` | `repair_time.json` |
| Table 5 (published designs) | `e0_theory.py d` (after `e2_rrap.py A`) | `theory_d.json` |
| Table 6, Figs. 6 and 7 | `e2_rrap.py A 5`, `B`, `E` | `rrap_A/B/E.json` |
| Table 7, Fig. 8 | `e2_rrap.py H 5`, `I 5` | `rrap_H/I.json` |
| Table 8 (wrong assumptions) | `e4_mismatch.py`, `e11_example.py` | `mismatch.json`, `example.json` |
| Idle switch failures, parameter uncertainty | `e2_rrap.py C 5`, `D 5` | `rrap_C/D.json` |
| Finer search | `e6_confirm.py`, `e12_audit_v2.py` | `confirm.txt`, `audit_v2.txt` |
| Shared pool, Fig. 9 | `e13_pool.py p`; map of Fig. 4: `e13_pool.py m` | `pool_p.json`, `pool_m.json` |
| Applications, Table 9, Fig. 10 | `e15_application.py` | `application.json` |

Figures: `new_rev1.py` (Figs. 1 and 10), `fig_states_r1.drawio` (Fig. 2), `new_v4.py a` and then `new_v4.py b` (Figs. 3, 4, 6 to 9), `new_v5.py` (Fig. 5).

Most scripts need less than one minute. The allocation runs (`e2_rrap.py`) need one to five minutes each on five cores.

## Input data from other sources
- Benchmarks P1 and P2 and the published designs: see the references of the paper.
- Pumps: INL/EXT-21-65055, https://doi.org/10.2172/1847110, Table 45 (values are written in `e15_application.py`).
- DC power supply: https://doi.org/10.1007/s41872-025-00377-8.

## License
To be chosen by the authors before publication.
