# Results summary (LCRSE manuscript, 2026-12-25). Deterministic exact model; seeds fixed in the scripts.
- Theorem 1 (p=0, w=0): 11,265 exact comparisons, 50,000 simulated paths, 0 violations (theory_a, theory_b).
- Theorem 2 (one spare): 4,500 comparisons, 0 violations; equal to 1.1e-15 at w = lambda (theory_a).
- Eq. (11), p*: median/max relative error 0.3/4.3 % (1 spare, n=142), 4.7/32 % (2, n=131), 0.5/9.0 % (3, n=146) (theory_c). Eq. (8) for K=2,3 converges to exact (generalK).
- K>=2 with a spare never optimal at fixed n for p=0: 5,200 random cases (never1, never2). Not proved for several spares.
- Published designs (Zavieh et al. 2022): 8 of 10 values reproduced to nine digits with p=1 (theory_d). P2 rho=.99 needs rho applied once; P2 rho=.95 printed design breaks the cost limit by 15.24.
- Optimal designs (rrap_A): p=0 never uses K>1; p=1 lowers unreliability 15-32 % (P1) and 3-30 % (P2) for rho<=.95, 0 at .99. Finer search reproduces all optima to 2.4e-13 (confirm).
- Improved P1 design, rho=.99: R=0.999995162 vs published 0.999993926 (20 % less unreliability), closed form agrees.
- Repair sweep (rrap_B): K>1 enters at p=.80/.40 (P1, rho=.8/.9) and .60/.55 (P2). Idle sweep (rrap_C) and uncertainty (rrap_D): no K>1 at p=0.
- Wrong assumption (mismatch): actual/predicted up to 4.93, actual/best up to 4.18.
- Repair time limit (repair_time): Eq. (12) always on the safe side of the exact chain.

## Added for version 2: interruption (c = probability of surviving a switchover with no other unit running)
- Theorem 1(a), K>=2: 2,196 chain and 43,844 simulated comparisons, 0 violations; Theorem 2(b): 6,000, 0 violations (interrupt_a).
- Critical c, Eq. (13) vs exact: 475 cases, max error 0.0083, median <= 1.5e-4 (interrupt_b). Weibull limits for one spare: interrupt_c. Hold-up ratio, Eq. (15): at most 1.22 % below exact (interrupt_d).
- p=0 optimal designs (rrap_H): K=2 enters at 4 % loss (P1, rho>=.95) and 6/8/20 % (P2, rho .99/.95/.90); never K>2. Gain at c=0: P1 0/9.0/30.3 %, P2 12.0/21.3/48.8 % for rho .90/.95/.99. Finer search agrees to 2.1e-13 (audit_v2).
- p=1 with interruptions: rrap_I. Ignoring a 10 % loss: actual/predicted up to 9.23, actual/best up to 2.61; worked example (assumed inputs): example.json.

## Added for version 3
- k-out-of-n chain (chain_k.py) agrees with model.py for k=1 to 1.8e-15. Theorem 1 for k=2..8: 2271 (a) + 1500 (b) comparisons, 0 violations (pool_t).
- Rule for k-out-of-n, Eq. (16): 450 cases, max error of critical c 0.0013 for k*lam*T<0.3, 0.024 up to 1 (pool_r).
- Map F2/F1, nA=2, nS=1, lam*T=0.1 (pool_m, pool_x). Shared pool N=7, 8 spares, lam*T=0.3, rho=.97 (pool_p): best 2 active spares with repair (1.43e-3), 6 without (2.95e-3); wrong assumption 2.56e-2 (8.7x).
- S-RAP check (srap_check.txt): published values follow if one extra refill attempt is made after a switchover without an active spare; the printed Algorithm 4 has no such attempt (differences up to 0.03).
