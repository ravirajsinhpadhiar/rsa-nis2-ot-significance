# rsa-nis2-ot-significance

Scripts for the paper *A Time-Aware Significance Assessment Layer between IEC 62443 Monitoring and NIS2 Reporting in Industrial Cyber-Physical Systems* (IEEE ISIE 2027 submission).

The Regulatory Significance Assessment (RSA) scores an OT incident on seven ordinal indicators (A, O, F, S, P, D, C; 0-4), computes `RSA = 25 * sum(w_i * v_i)` and flags the incident as significant if `RSA >= 45` or `max(O, F, D) >= 3`.

## Files

| File | Purpose |
|---|---|
| `rsa_recompute.py` | Recomputes the ten-scenario results (Tables II-III), baselines (Any-2, Sum-6, O-alone), Wilson interval, threshold and weight sensitivity, the Poland CHP retrospective and the case study. Needs only `numpy`. |
| `hai_rsa.py` | Scores the 50 labelled attack episodes of HAI 21.03 (Sec. VII-B, Table IV). Needs `numpy` and `pandas`. |

## Run

```bash
python3 rsa_recompute.py

git clone --depth 1 https://github.com/icsdataset/hai.git
python3 hai_rsa.py hai/hai-21.03
```

Expected HAI output: median max|z| 156.4, max 15007; reference-significant 25, Any-2 50, Sum-6 11, O-alone 25; hybrid rule flags 43/39/34/25/25 of 50 episodes at T = 35/40/45/50/55.

## HAI parameters

A = 4 (boiler, turbine) or 3 (water treatment), maximum over affected processes; P = number of flagged processes; S = 4 for the nine attacks on `P2_AutoSD` (safety trip), otherwise 3; D = 1; C = 0; F = min(4, round(O * min(duration in minutes, 10) / 10)); O = log10-quartile bucket (1-4) of the maximum absolute z-score over all sensors of the affected processes against the 300 s pre-attack baseline (zero-variance sensors skipped).

RSA is a research abstraction and not a legally prescribed formula.
