# Kinetic PINNs (causal -> plain, 120k) against CORE2D

Criteria (fixed in `analysis/acceptance.py`):

- `node_nrmse`: {'solute': 0.05, 'mineral': 0.1}
- `node_nse`: {'solute': 0.95, 'mineral': 0.9}
- `field_nrmse`: {'solute': 0.05, 'mineral': 0.1}
- `integral_rel_err`: 0.1
- `t50_rel_err`: 0.1
- `sign_agreement`: 1.0
- thresholds relaxed to 3× the CORE2D discretization error where that is larger
- mineral checks use all nodes, including CORE2D's inflow nodes
- PINN field RMSE ≤ 1/3 of the kinetic-vs-equilibrium signal

## Summary

| case | checks | failed | verdict |
|---|---|---|---|
| K1-1D-Da0.1 | 31 | 0 | **PASS** |
| K1-1D-Da1 | 29 | 1 | **FAIL** |
| K1-1D-Da10 | 28 | 2 | **FAIL** |
| K1-2D-Da0.1 | 31 | 6 | **FAIL** |
| K1-2D-Da1 | 31 | 5 | **FAIL** |
| K1-2D-Da10 | 29 | 7 | **FAIL** |
| K2-1D | 31 | 0 | **PASS** |
| K2-2D | 31 | 8 | **FAIL** |
| K3-1D | 50 | 0 | **PASS** |
| K3-2D | 51 | 13 | **FAIL** |

## K1-1D-Da0.1

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| CORE2D discretization NRMSE (info) | A+ | K1_k1e-3_disc_t | 0.000483 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K1_k1e-3_disc_t | 0.000605 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K1_k1e-3_disc_t | 8.43e-05 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | K1_k1e-3_disc_x | 0.000339 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K1_k1e-3_disc_x | 0.000438 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K1_k1e-3_disc_x | 7.06e-05 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | sum = estimate | 0.000822 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | B- | sum = estimate | 0.00104 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | AB | sum = estimate | 0.000155 |  | info | thresholds relaxed to 3x this where larger |
| node NRMSE | A+ | node 21 (x=2) | 0.0047 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 21 (x=2) | 0.999 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 21 (x=2) | 0.0341 | <= 0.1 | ✅ | t50 CORE2D 13.1 d, PINN 13.5 d |
| node NRMSE | A+ | node 42 (x=4) | 0.00336 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 42 (x=4) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 42 (x=4) | 0.0129 | <= 0.1 | ✅ | t50 CORE2D 30.8 d, PINN 31.2 d |
| node NRMSE | A+ | node 71 (x=7) | 0.00343 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 71 (x=7) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 71 (x=7) | 0.00894 | <= 0.1 | ✅ | t50 CORE2D 58.8 d, PINN 59.3 d |
| node NRMSE | B- | node 21 (x=2) | 0.00487 | <= 0.05 | ✅ |  |
| node NSE | B- | node 21 (x=2) | 0.999 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 21 (x=2) | 0.0353 | <= 0.1 | ✅ | t50 CORE2D 12.5 d, PINN 12.9 d |
| node NRMSE | B- | node 42 (x=4) | 0.00317 | <= 0.05 | ✅ |  |
| node NSE | B- | node 42 (x=4) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 42 (x=4) | 0.0154 | <= 0.1 | ✅ | t50 CORE2D 29.1 d, PINN 29.6 d |
| node NRMSE | B- | node 71 (x=7) | 0.00285 | <= 0.05 | ✅ |  |
| node NSE | B- | node 71 (x=7) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 71 (x=7) | 0.00883 | <= 0.1 | ✅ | t50 CORE2D 54.8 d, PINN 55.3 d |
| node NRMSE | AB | node 21 (x=2) | 0.00173 | <= 0.1 | ✅ |  |
| node NSE | AB | node 21 (x=2) | 1 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 42 (x=4) | 0.00187 | <= 0.1 | ✅ |  |
| node NSE | AB | node 42 (x=4) | 1 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 71 (x=7) | 0.00161 | <= 0.1 | ✅ |  |
| node NSE | AB | node 71 (x=7) | 1 | >= 0.9 | ✅ |  |
| field NRMSE | A+ | all snapshots | 0.0113 | <= 0.05 | ✅ |  |
| field NRMSE | B- | all snapshots | 0.0109 | <= 0.05 | ✅ |  |
| field NRMSE | AB | all snapshots | 0.0823 | <= 0.1 | ✅ |  |
| ∫ΔM relative error | AB | t = 300 d | 0.00713 | <= 0.1 | ✅ | ∫ΔM CORE2D -1.473, PINN -1.483 |
| ΔM sign agreement | AB | 2462 significant points | 1 | >= 1 | ✅ |  |
| PINN RMSE / kinetic signal | A+ | all snapshots | 0.0242 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.0929, PINN RMSE 0.00225 |
| PINN RMSE / kinetic signal | B- | all snapshots | 0.0118 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.0929, PINN RMSE 0.00109 |

## K1-1D-Da1

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| CORE2D discretization NRMSE (info) | A+ | K1_k1e-2_disc_t | 0.000362 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K1_k1e-2_disc_t | 0.000329 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K1_k1e-2_disc_t | 2.98e-05 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | K1_k1e-2_disc_x | 0.000389 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K1_k1e-2_disc_x | 0.000572 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K1_k1e-2_disc_x | 0.000181 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | sum = estimate | 0.000751 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | B- | sum = estimate | 0.0009 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | AB | sum = estimate | 0.000211 |  | info | thresholds relaxed to 3x this where larger |
| node NRMSE | A+ | node 21 (x=2) | 0.00356 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 21 (x=2) | 0.999 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 21 (x=2) | 0.0398 | <= 0.1 | ✅ | t50 CORE2D 10.9 d, PINN 11.3 d |
| node NRMSE | A+ | node 42 (x=4) | 0.00186 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 42 (x=4) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 42 (x=4) | 0.0146 | <= 0.1 | ✅ | t50 CORE2D 27.7 d, PINN 28.1 d |
| node NRMSE | A+ | node 71 (x=7) | 0.0015 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 71 (x=7) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 71 (x=7) | 0.00814 | <= 0.1 | ✅ | t50 CORE2D 58.1 d, PINN 58.6 d |
| node NRMSE | B- | node 21 (x=2) | 0.00204 | <= 0.05 | ✅ |  |
| node NSE | B- | node 21 (x=2) | 0.995 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 21 (x=2) | 0.102 | <= 0.1 | ❌ | t50 CORE2D 6.4 d, PINN 7.1 d |
| node NRMSE | B- | node 42 (x=4) | 0.000574 | <= 0.05 | ✅ |  |
| node NSE | B- | node 42 (x=4) | 1 | >= 0.95 | ✅ |  |
| node NRMSE | B- | node 71 (x=7) | 0.000741 | <= 0.05 | ✅ |  |
| node NSE | B- | node 71 (x=7) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 71 (x=7) | 0.00611 | <= 0.1 | ✅ | t50 CORE2D 70.4 d, PINN 70.8 d |
| node NRMSE | AB | node 21 (x=2) | 0.00102 | <= 0.1 | ✅ |  |
| node NSE | AB | node 21 (x=2) | 1 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 42 (x=4) | 0.000511 | <= 0.1 | ✅ |  |
| node NSE | AB | node 42 (x=4) | 1 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 71 (x=7) | 0.000196 | <= 0.1 | ✅ |  |
| field NRMSE | A+ | all snapshots | 0.00524 | <= 0.05 | ✅ |  |
| field NRMSE | B- | all snapshots | 0.00334 | <= 0.05 | ✅ |  |
| field NRMSE | AB | all snapshots | 0.0864 | <= 0.1 | ✅ |  |
| ∫ΔM relative error | AB | t = 300 d | 0.038 | <= 0.1 | ✅ | ∫ΔM CORE2D -5.028, PINN -5.219 |
| ΔM sign agreement | AB | 1428 significant points | 1 | >= 1 | ✅ |  |
| PINN RMSE / kinetic signal | A+ | all snapshots | 0.0248 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.0423, PINN RMSE 0.00105 |
| PINN RMSE / kinetic signal | B- | all snapshots | 0.0102 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.0423, PINN RMSE 0.000433 |

## K1-1D-Da10

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| CORE2D discretization NRMSE (info) | A+ | K1_k1e-1_disc_t | 0.000305 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K1_k1e-1_disc_t | 0.00028 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K1_k1e-1_disc_t | 1.03e-05 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | K1_k1e-1_disc_x | 0.000928 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K1_k1e-1_disc_x | 0.00141 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K1_k1e-1_disc_x | 0.00126 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | sum = estimate | 0.00123 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | B- | sum = estimate | 0.00169 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | AB | sum = estimate | 0.00127 |  | info | thresholds relaxed to 3x this where larger |
| node NRMSE | A+ | node 21 (x=2) | 0.00713 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 21 (x=2) | 0.987 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 21 (x=2) | 0.0789 | <= 0.1 | ✅ | t50 CORE2D 12.9 d, PINN 13.9 d |
| node NRMSE | A+ | node 42 (x=4) | 0.00378 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 42 (x=4) | 0.998 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 42 (x=4) | 0.0377 | <= 0.1 | ✅ | t50 CORE2D 31.7 d, PINN 32.9 d |
| node NRMSE | A+ | node 71 (x=7) | 0.00237 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 71 (x=7) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 71 (x=7) | 0.0132 | <= 0.1 | ✅ | t50 CORE2D 60.5 d, PINN 59.7 d |
| node NRMSE | B- | node 21 (x=2) | 0.00412 | <= 0.05 | ✅ |  |
| node NSE | B- | node 21 (x=2) | 0.991 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 21 (x=2) | 0.0292 | <= 0.1 | ✅ | t50 CORE2D 15.4 d, PINN 15.8 d |
| node NRMSE | B- | node 42 (x=4) | 0.00261 | <= 0.05 | ✅ |  |
| node NSE | B- | node 42 (x=4) | 0.998 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 42 (x=4) | 0.0341 | <= 0.1 | ✅ | t50 CORE2D 33.5 d, PINN 34.6 d |
| node NRMSE | B- | node 71 (x=7) | 0.0017 | <= 0.05 | ✅ |  |
| node NSE | B- | node 71 (x=7) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 71 (x=7) | 0.0151 | <= 0.1 | ✅ | t50 CORE2D 63.4 d, PINN 62.4 d |
| node NRMSE | AB | node 21 (x=2) | 0.000998 | <= 0.1 | ✅ |  |
| node NRMSE | AB | node 42 (x=4) | 0.000251 | <= 0.1 | ✅ |  |
| node NRMSE | AB | node 71 (x=7) | 0.000562 | <= 0.1 | ✅ |  |
| field NRMSE | A+ | all snapshots | 0.0163 | <= 0.05 | ✅ |  |
| field NRMSE | B- | all snapshots | 0.0131 | <= 0.05 | ✅ |  |
| field NRMSE | AB | all snapshots | 0.108 | <= 0.1 | ❌ |  |
| ∫ΔM relative error | AB | t = 300 d | 0.21 | <= 0.1 | ❌ | ∫ΔM CORE2D -9.663, PINN -11.7 |
| ΔM sign agreement | AB | 345 significant points | 1 | >= 1 | ✅ |  |
| PINN RMSE / kinetic signal | A+ | all snapshots | 0.197 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.0166, PINN RMSE 0.00327 |
| PINN RMSE / kinetic signal | B- | all snapshots | 0.104 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.0166, PINN RMSE 0.00173 |

## K2-1D

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| CORE2D discretization NRMSE (info) | A+ | K2_k1e-3_disc_t | 0.000805 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B-2 | K2_k1e-3_disc_t | 0.000447 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A2B | K2_k1e-3_disc_t | 9.69e-05 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | K2_k1e-3_disc_x | 0.000572 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B-2 | K2_k1e-3_disc_x | 0.000301 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A2B | K2_k1e-3_disc_x | 8.96e-05 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | sum = estimate | 0.00138 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | B-2 | sum = estimate | 0.000748 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | A2B | sum = estimate | 0.000187 |  | info | thresholds relaxed to 3x this where larger |
| node NRMSE | A+ | node 21 (x=2) | 0.00152 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 21 (x=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 21 (x=2) | 0.0295 | <= 0.1 | ✅ | t50 CORE2D 27.6 d, PINN 28.4 d |
| node NRMSE | A+ | node 42 (x=4) | 0.00185 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 42 (x=4) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 42 (x=4) | 0.00466 | <= 0.1 | ✅ | t50 CORE2D 48.2 d, PINN 48.4 d |
| node NRMSE | A+ | node 71 (x=7) | 0.00415 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 71 (x=7) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 71 (x=7) | 0.00798 | <= 0.1 | ✅ | t50 CORE2D 79.6 d, PINN 80.2 d |
| node NRMSE | B-2 | node 21 (x=2) | 0.00483 | <= 0.05 | ✅ |  |
| node NSE | B-2 | node 21 (x=2) | 0.999 | >= 0.95 | ✅ |  |
| t50 relative error | B-2 | node 21 (x=2) | 0.0295 | <= 0.1 | ✅ | t50 CORE2D 13.3 d, PINN 13.7 d |
| node NRMSE | B-2 | node 42 (x=4) | 0.00344 | <= 0.05 | ✅ |  |
| node NSE | B-2 | node 42 (x=4) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | B-2 | node 42 (x=4) | 0.0129 | <= 0.1 | ✅ | t50 CORE2D 31.5 d, PINN 31.9 d |
| node NRMSE | B-2 | node 71 (x=7) | 0.00366 | <= 0.05 | ✅ |  |
| node NSE | B-2 | node 71 (x=7) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | B-2 | node 71 (x=7) | 0.00973 | <= 0.1 | ✅ | t50 CORE2D 60.1 d, PINN 60.7 d |
| node NRMSE | A2B | node 21 (x=2) | 0.00159 | <= 0.1 | ✅ |  |
| node NSE | A2B | node 21 (x=2) | 1 | >= 0.9 | ✅ |  |
| node NRMSE | A2B | node 42 (x=4) | 0.000956 | <= 0.1 | ✅ |  |
| node NSE | A2B | node 42 (x=4) | 1 | >= 0.9 | ✅ |  |
| node NRMSE | A2B | node 71 (x=7) | 0.0012 | <= 0.1 | ✅ |  |
| node NSE | A2B | node 71 (x=7) | 1 | >= 0.9 | ✅ |  |
| field NRMSE | A+ | all snapshots | 0.0114 | <= 0.05 | ✅ |  |
| field NRMSE | B-2 | all snapshots | 0.0115 | <= 0.05 | ✅ |  |
| field NRMSE | A2B | all snapshots | 0.0833 | <= 0.1 | ✅ |  |
| ∫ΔM relative error | A2B | t = 300 d | 0.0128 | <= 0.1 | ✅ | ∫ΔM CORE2D -1.118, PINN -1.132 |
| ΔM sign agreement | A2B | 2183 significant points | 1 | >= 1 | ✅ |  |
| PINN RMSE / kinetic signal | A+ | all snapshots | 0.0207 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.0402, PINN RMSE 0.000831 |
| PINN RMSE / kinetic signal | B-2 | all snapshots | 0.228 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.0201, PINN RMSE 0.00458 |

## K3-1D

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| CORE2D discretization NRMSE (info) | A+ | K3_k1e-3_disc_t | 0.000453 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K3_k1e-3_disc_t | 0.000503 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | C+ | K3_k1e-3_disc_t | 0.000466 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K3_k1e-3_disc_t | 0.000295 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | CB | K3_k1e-3_disc_t | 0.000136 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | K3_k1e-3_disc_x | 0.000336 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K3_k1e-3_disc_x | 0.000406 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | C+ | K3_k1e-3_disc_x | 0.00028 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K3_k1e-3_disc_x | 0.000225 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | CB | K3_k1e-3_disc_x | 0.000557 |  | info | 2 x difference from base run on 3111 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | sum = estimate | 0.000789 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | B- | sum = estimate | 0.000909 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | C+ | sum = estimate | 0.000747 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | AB | sum = estimate | 0.00052 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | CB | sum = estimate | 0.000693 |  | info | thresholds relaxed to 3x this where larger |
| node NRMSE | A+ | node 21 (x=2) | 0.00371 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 21 (x=2) | 0.999 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 21 (x=2) | 0.0257 | <= 0.1 | ✅ | t50 CORE2D 15.1 d, PINN 15.5 d |
| node NRMSE | A+ | node 42 (x=4) | 0.00318 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 42 (x=4) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 42 (x=4) | 0.0179 | <= 0.1 | ✅ | t50 CORE2D 35.0 d, PINN 35.6 d |
| node NRMSE | A+ | node 71 (x=7) | 0.00437 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 71 (x=7) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 71 (x=7) | 0.0111 | <= 0.1 | ✅ | t50 CORE2D 63.9 d, PINN 64.6 d |
| node NRMSE | B- | node 21 (x=2) | 0.00796 | <= 0.05 | ✅ |  |
| node NSE | B- | node 21 (x=2) | 0.997 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 21 (x=2) | 0.0668 | <= 0.1 | ✅ | t50 CORE2D 10.1 d, PINN 10.7 d |
| node NRMSE | B- | node 42 (x=4) | 0.00713 | <= 0.05 | ✅ |  |
| node NSE | B- | node 42 (x=4) | 0.999 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 42 (x=4) | 0.0299 | <= 0.1 | ✅ | t50 CORE2D 22.3 d, PINN 22.9 d |
| node NRMSE | B- | node 71 (x=7) | 0.00652 | <= 0.05 | ✅ |  |
| node NSE | B- | node 71 (x=7) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 71 (x=7) | 0.0176 | <= 0.1 | ✅ | t50 CORE2D 43.0 d, PINN 43.8 d |
| node NRMSE | C+ | node 21 (x=2) | 0.00469 | <= 0.05 | ✅ |  |
| node NSE | C+ | node 21 (x=2) | 0.999 | >= 0.95 | ✅ |  |
| t50 relative error | C+ | node 21 (x=2) | 0.0226 | <= 0.1 | ✅ | t50 CORE2D 16.6 d, PINN 17.0 d |
| node NRMSE | C+ | node 42 (x=4) | 0.00328 | <= 0.05 | ✅ |  |
| node NSE | C+ | node 42 (x=4) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | C+ | node 42 (x=4) | 0.00818 | <= 0.1 | ✅ | t50 CORE2D 40.8 d, PINN 41.2 d |
| node NRMSE | C+ | node 71 (x=7) | 0.0045 | <= 0.05 | ✅ |  |
| node NSE | C+ | node 71 (x=7) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | C+ | node 71 (x=7) | 0.008 | <= 0.1 | ✅ | t50 CORE2D 75.8 d, PINN 76.4 d |
| node NRMSE | AB | node 21 (x=2) | 0.00131 | <= 0.1 | ✅ |  |
| node NSE | AB | node 21 (x=2) | 1 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 42 (x=4) | 0.00406 | <= 0.1 | ✅ |  |
| node NSE | AB | node 42 (x=4) | 1 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 71 (x=7) | 0.00189 | <= 0.1 | ✅ |  |
| node NSE | AB | node 71 (x=7) | 1 | >= 0.9 | ✅ |  |
| node NRMSE | CB | node 21 (x=2) | 0.0017 | <= 0.1 | ✅ |  |
| node NSE | CB | node 21 (x=2) | 0.999 | >= 0.9 | ✅ |  |
| node NRMSE | CB | node 42 (x=4) | 0.000765 | <= 0.1 | ✅ |  |
| node NSE | CB | node 42 (x=4) | 0.999 | >= 0.9 | ✅ |  |
| node NRMSE | CB | node 71 (x=7) | 0.000427 | <= 0.1 | ✅ |  |
| field NRMSE | A+ | all snapshots | 0.0115 | <= 0.05 | ✅ |  |
| field NRMSE | B- | all snapshots | 0.0134 | <= 0.05 | ✅ |  |
| field NRMSE | C+ | all snapshots | 0.0138 | <= 0.05 | ✅ |  |
| field NRMSE | AB | all snapshots | 0.0657 | <= 0.1 | ✅ |  |
| field NRMSE | CB | all snapshots | 0.0989 | <= 0.1 | ✅ |  |
| ∫ΔM relative error | AB | t = 300 d | 0.00298 | <= 0.1 | ✅ | ∫ΔM CORE2D -2.399, PINN -2.406 |
| ΔM sign agreement | AB | 2553 significant points | 1 | >= 1 | ✅ |  |
| ∫ΔM relative error | CB | t = 300 d | 0.0666 | <= 0.1 | ✅ | ∫ΔM CORE2D 8.321, PINN 8.875 |
| ΔM sign agreement | CB | 1992 significant points | 1 | >= 1 | ✅ |  |
| PINN RMSE / kinetic signal | A+ | all snapshots | 0.00297 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.712, PINN RMSE 0.00212 |
| PINN RMSE / kinetic signal | B- | all snapshots | 0.107 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.0605, PINN RMSE 0.00646 |
| PINN RMSE / kinetic signal | C+ | all snapshots | 0.0206 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.657, PINN RMSE 0.0135 |

## K1-2D-Da0.1

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| CORE2D discretization NRMSE (info) | A+ | K1_k1e-3_disc_t | 0.000123 |  | info | 2 x difference from base run on 65331 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K1_k1e-3_disc_t | 0.000118 |  | info | 2 x difference from base run on 65331 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K1_k1e-3_disc_t | 0.000104 |  | info | 2 x difference from base run on 65331 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | K1_k1e-3_disc_x | 0.001 |  | info | 1 x difference from base run on 33306 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K1_k1e-3_disc_x | 0.001 |  | info | 1 x difference from base run on 33306 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K1_k1e-3_disc_x | 0.000786 |  | info | 1 x difference from base run on 33306 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | K1_k1e-3_disc_y | 0.0156 |  | info | 1 x difference from base run on 34221 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K1_k1e-3_disc_y | 0.0156 |  | info | 1 x difference from base run on 34221 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K1_k1e-3_disc_y | 0.00585 |  | info | 1 x difference from base run on 34221 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | sum = estimate | 0.0168 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | B- | sum = estimate | 0.0168 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | AB | sum = estimate | 0.00674 |  | info | thresholds relaxed to 3x this where larger |
| node NRMSE | A+ | node 221 (x=2, y=2) | 0.00739 | <= 0.0503 | ✅ |  |
| node NSE | A+ | node 221 (x=2, y=2) | 0.98 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 221 (x=2, y=2) | 0.157 | <= 0.1 | ❌ | t50 CORE2D 4.1 d, PINN 4.8 d |
| node NRMSE | A+ | node 431 (x=4, y=2) | 0.0133 | <= 0.0503 | ✅ |  |
| node NSE | A+ | node 431 (x=4, y=2) | 0.969 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 431 (x=4, y=2) | 0.0388 | <= 0.1 | ✅ | t50 CORE2D 18.0 d, PINN 17.3 d |
| node NRMSE | A+ | node 746 (x=7, y=2) | 0.0223 | <= 0.0503 | ✅ |  |
| node NSE | A+ | node 746 (x=7, y=2) | 0.952 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 746 (x=7, y=2) | 0.0317 | <= 0.1 | ✅ | t50 CORE2D 38.7 d, PINN 37.5 d |
| node NRMSE | B- | node 221 (x=2, y=2) | 0.00595 | <= 0.0503 | ✅ |  |
| node NSE | B- | node 221 (x=2, y=2) | 0.985 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 221 (x=2, y=2) | 0.112 | <= 0.1 | ❌ | t50 CORE2D 3.9 d, PINN 4.3 d |
| node NRMSE | B- | node 431 (x=4, y=2) | 0.013 | <= 0.0503 | ✅ |  |
| node NSE | B- | node 431 (x=4, y=2) | 0.962 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 431 (x=4, y=2) | 0.0557 | <= 0.1 | ✅ | t50 CORE2D 16.4 d, PINN 15.5 d |
| node NRMSE | B- | node 746 (x=7, y=2) | 0.024 | <= 0.0503 | ✅ |  |
| node NSE | B- | node 746 (x=7, y=2) | 0.922 | >= 0.95 | ❌ |  |
| t50 relative error | B- | node 746 (x=7, y=2) | 0.0258 | <= 0.1 | ✅ | t50 CORE2D 36.6 d, PINN 37.6 d |
| node NRMSE | AB | node 221 (x=2, y=2) | 0.00546 | <= 0.1 | ✅ |  |
| node NSE | AB | node 221 (x=2, y=2) | 1 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 431 (x=4, y=2) | 0.0141 | <= 0.1 | ✅ |  |
| node NSE | AB | node 431 (x=4, y=2) | 0.996 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 746 (x=7, y=2) | 0.0345 | <= 0.1 | ✅ |  |
| node NSE | AB | node 746 (x=7, y=2) | 0.968 | >= 0.9 | ✅ |  |
| field NRMSE | A+ | all snapshots | 0.0276 | <= 0.0503 | ✅ |  |
| field NRMSE | B- | all snapshots | 0.0282 | <= 0.0503 | ✅ |  |
| field NRMSE | AB | all snapshots | 0.0538 | <= 0.1 | ✅ |  |
| ∫ΔM relative error | AB | t = 300 d | 0.0346 | <= 0.1 | ✅ | ∫ΔM CORE2D 1.753, PINN 1.692 |
| ΔM sign agreement | AB | 54958 significant points | 0.998 | >= 1 | ❌ |  |
| PINN RMSE / kinetic signal | A+ | all snapshots | 0.367 | <= 0.333 | ❌ | signal = RMSE(kinetic - equilibrium) = 0.0225, PINN RMSE 0.00827 |
| PINN RMSE / kinetic signal | B- | all snapshots | 0.376 | <= 0.333 | ❌ | signal = RMSE(kinetic - equilibrium) = 0.0225, PINN RMSE 0.00846 |

## K1-2D-Da1

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| CORE2D discretization NRMSE (info) | A+ | K1_k1e-2_disc_t | 0.000134 |  | info | 2 x difference from base run on 65331 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K1_k1e-2_disc_t | 0.000109 |  | info | 2 x difference from base run on 65331 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K1_k1e-2_disc_t | 5.1e-05 |  | info | 2 x difference from base run on 65331 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | K1_k1e-2_disc_x | 0.001 |  | info | 1 x difference from base run on 33306 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K1_k1e-2_disc_x | 0.001 |  | info | 1 x difference from base run on 33306 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K1_k1e-2_disc_x | 0.000923 |  | info | 1 x difference from base run on 33306 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | K1_k1e-2_disc_y | 0.0157 |  | info | 1 x difference from base run on 34221 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K1_k1e-2_disc_y | 0.0156 |  | info | 1 x difference from base run on 34221 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K1_k1e-2_disc_y | 0.00649 |  | info | 1 x difference from base run on 34221 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | sum = estimate | 0.0168 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | B- | sum = estimate | 0.0168 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | AB | sum = estimate | 0.00746 |  | info | thresholds relaxed to 3x this where larger |
| node NRMSE | A+ | node 221 (x=2, y=2) | 0.0086 | <= 0.0504 | ✅ |  |
| node NSE | A+ | node 221 (x=2, y=2) | 0.978 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 221 (x=2, y=2) | 0.179 | <= 0.1 | ❌ | t50 CORE2D 4.4 d, PINN 5.2 d |
| node NRMSE | A+ | node 431 (x=4, y=2) | 0.0149 | <= 0.0504 | ✅ |  |
| node NSE | A+ | node 431 (x=4, y=2) | 0.969 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 431 (x=4, y=2) | 0.0401 | <= 0.1 | ✅ | t50 CORE2D 18.2 d, PINN 17.5 d |
| node NRMSE | A+ | node 746 (x=7, y=2) | 0.0239 | <= 0.0504 | ✅ |  |
| node NSE | A+ | node 746 (x=7, y=2) | 0.958 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 746 (x=7, y=2) | 0.0741 | <= 0.1 | ✅ | t50 CORE2D 37.4 d, PINN 34.6 d |
| node NRMSE | B- | node 221 (x=2, y=2) | 0.00564 | <= 0.0503 | ✅ |  |
| node NSE | B- | node 221 (x=2, y=2) | 0.983 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 221 (x=2, y=2) | 0.125 | <= 0.1 | ❌ | t50 CORE2D 3.6 d, PINN 4.1 d |
| node NRMSE | B- | node 431 (x=4, y=2) | 0.00959 | <= 0.0503 | ✅ |  |
| node NSE | B- | node 431 (x=4, y=2) | 0.971 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 431 (x=4, y=2) | 0.081 | <= 0.1 | ✅ | t50 CORE2D 15.8 d, PINN 14.5 d |
| node NRMSE | B- | node 746 (x=7, y=2) | 0.0159 | <= 0.0503 | ✅ |  |
| node NSE | B- | node 746 (x=7, y=2) | 0.949 | >= 0.95 | ❌ |  |
| t50 relative error | B- | node 746 (x=7, y=2) | 0.0804 | <= 0.1 | ✅ | t50 CORE2D 38.4 d, PINN 35.3 d |
| node NRMSE | AB | node 221 (x=2, y=2) | 0.0122 | <= 0.1 | ✅ |  |
| node NSE | AB | node 221 (x=2, y=2) | 0.996 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 431 (x=4, y=2) | 0.00958 | <= 0.1 | ✅ |  |
| node NSE | AB | node 431 (x=4, y=2) | 0.992 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 746 (x=7, y=2) | 0.00539 | <= 0.1 | ✅ |  |
| node NSE | AB | node 746 (x=7, y=2) | 0.988 | >= 0.9 | ✅ |  |
| field NRMSE | A+ | all snapshots | 0.0284 | <= 0.0504 | ✅ |  |
| field NRMSE | B- | all snapshots | 0.0228 | <= 0.0503 | ✅ |  |
| field NRMSE | AB | all snapshots | 0.0439 | <= 0.1 | ✅ |  |
| ∫ΔM relative error | AB | t = 300 d | 0.0375 | <= 0.1 | ✅ | ∫ΔM CORE2D 7.405, PINN 7.682 |
| ΔM sign agreement | AB | 47781 significant points | 1 | >= 1 | ✅ |  |
| PINN RMSE / kinetic signal | A+ | all snapshots | 0.768 | <= 0.333 | ❌ | signal = RMSE(kinetic - equilibrium) = 0.0111, PINN RMSE 0.00851 |
| PINN RMSE / kinetic signal | B- | all snapshots | 0.618 | <= 0.333 | ❌ | signal = RMSE(kinetic - equilibrium) = 0.0111, PINN RMSE 0.00684 |

## K1-2D-Da10

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| CORE2D discretization NRMSE (info) | A+ | K1_k1e-1_disc_t | 0.000151 |  | info | 2 x difference from base run on 65331 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K1_k1e-1_disc_t | 9e-05 |  | info | 2 x difference from base run on 65331 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K1_k1e-1_disc_t | 3.46e-05 |  | info | 2 x difference from base run on 65331 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | K1_k1e-1_disc_x | 0.00101 |  | info | 1 x difference from base run on 33306 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K1_k1e-1_disc_x | 0.000995 |  | info | 1 x difference from base run on 33306 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K1_k1e-1_disc_x | 0.00132 |  | info | 1 x difference from base run on 33306 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | K1_k1e-1_disc_y | 0.0157 |  | info | 1 x difference from base run on 34221 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K1_k1e-1_disc_y | 0.0156 |  | info | 1 x difference from base run on 34221 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K1_k1e-1_disc_y | 0.00797 |  | info | 1 x difference from base run on 34221 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | sum = estimate | 0.0168 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | B- | sum = estimate | 0.0167 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | AB | sum = estimate | 0.00932 |  | info | thresholds relaxed to 3x this where larger |
| node NRMSE | A+ | node 221 (x=2, y=2) | 0.00903 | <= 0.0505 | ✅ |  |
| node NSE | A+ | node 221 (x=2, y=2) | 0.978 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 221 (x=2, y=2) | 0.191 | <= 0.1 | ❌ | t50 CORE2D 4.0 d, PINN 4.8 d |
| node NRMSE | A+ | node 431 (x=4, y=2) | 0.0103 | <= 0.0505 | ✅ |  |
| node NSE | A+ | node 431 (x=4, y=2) | 0.986 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 431 (x=4, y=2) | 0.0158 | <= 0.1 | ✅ | t50 CORE2D 16.0 d, PINN 15.7 d |
| node NRMSE | A+ | node 746 (x=7, y=2) | 0.0185 | <= 0.0505 | ✅ |  |
| node NSE | A+ | node 746 (x=7, y=2) | 0.976 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 746 (x=7, y=2) | 0.102 | <= 0.1 | ❌ | t50 CORE2D 35.6 d, PINN 32.0 d |
| node NRMSE | B- | node 221 (x=2, y=2) | 0.00397 | <= 0.0501 | ✅ |  |
| node NSE | B- | node 221 (x=2, y=2) | 0.99 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 221 (x=2, y=2) | 0.21 | <= 0.1 | ❌ | t50 CORE2D 4.0 d, PINN 4.9 d |
| node NRMSE | B- | node 431 (x=4, y=2) | 0.00711 | <= 0.0501 | ✅ |  |
| node NSE | B- | node 431 (x=4, y=2) | 0.982 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 431 (x=4, y=2) | 0.0147 | <= 0.1 | ✅ | t50 CORE2D 19.5 d, PINN 19.3 d |
| node NRMSE | B- | node 746 (x=7, y=2) | 0.0124 | <= 0.0501 | ✅ |  |
| node NSE | B- | node 746 (x=7, y=2) | 0.967 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 746 (x=7, y=2) | 0.0559 | <= 0.1 | ✅ | t50 CORE2D 41.9 d, PINN 39.5 d |
| node NRMSE | AB | node 221 (x=2, y=2) | 0.0123 | <= 0.1 | ✅ |  |
| node NSE | AB | node 221 (x=2, y=2) | 0.973 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 431 (x=4, y=2) | 0.00388 | <= 0.1 | ✅ |  |
| node NRMSE | AB | node 746 (x=7, y=2) | 0.000382 | <= 0.1 | ✅ |  |
| field NRMSE | A+ | all snapshots | 0.0287 | <= 0.0505 | ✅ |  |
| field NRMSE | B- | all snapshots | 0.0279 | <= 0.0501 | ✅ |  |
| field NRMSE | AB | all snapshots | 0.0666 | <= 0.1 | ✅ |  |
| ∫ΔM relative error | AB | t = 300 d | 0.27 | <= 0.1 | ❌ | ∫ΔM CORE2D 16.19, PINN 20.56 |
| ΔM sign agreement | AB | 13664 significant points | 0.99 | >= 1 | ❌ |  |
| PINN RMSE / kinetic signal | A+ | all snapshots | 2.05 | <= 0.333 | ❌ | signal = RMSE(kinetic - equilibrium) = 0.00419, PINN RMSE 0.00861 |
| PINN RMSE / kinetic signal | B- | all snapshots | 1.99 | <= 0.333 | ❌ | signal = RMSE(kinetic - equilibrium) = 0.00419, PINN RMSE 0.00836 |

## K2-2D

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| CORE2D discretization NRMSE (info) | A+ | K2_k1e-3_disc_t | 0.000105 |  | info | 2 x difference from base run on 65331 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B-2 | K2_k1e-3_disc_t | 0.000123 |  | info | 2 x difference from base run on 65331 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A2B | K2_k1e-3_disc_t | 4.13e-05 |  | info | 2 x difference from base run on 65331 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | K2_k1e-3_disc_x | 0.001 |  | info | 1 x difference from base run on 33306 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B-2 | K2_k1e-3_disc_x | 0.001 |  | info | 1 x difference from base run on 33306 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A2B | K2_k1e-3_disc_x | 0.000879 |  | info | 1 x difference from base run on 33306 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | K2_k1e-3_disc_y | 0.0156 |  | info | 1 x difference from base run on 34221 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B-2 | K2_k1e-3_disc_y | 0.0156 |  | info | 1 x difference from base run on 34221 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A2B | K2_k1e-3_disc_y | 0.00638 |  | info | 1 x difference from base run on 34221 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | sum = estimate | 0.0168 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | B-2 | sum = estimate | 0.0168 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | A2B | sum = estimate | 0.0073 |  | info | thresholds relaxed to 3x this where larger |
| node NRMSE | A+ | node 221 (x=2, y=2) | 0.0197 | <= 0.0503 | ✅ |  |
| node NSE | A+ | node 221 (x=2, y=2) | 0.752 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 221 (x=2, y=2) | 0.71 | <= 0.1 | ❌ | t50 CORE2D 3.4 d, PINN 5.8 d |
| node NRMSE | A+ | node 431 (x=4, y=2) | 0.00369 | <= 0.0503 | ✅ |  |
| node NSE | A+ | node 431 (x=4, y=2) | 0.994 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 431 (x=4, y=2) | 0.0725 | <= 0.1 | ✅ | t50 CORE2D 13.4 d, PINN 14.4 d |
| node NRMSE | A+ | node 746 (x=7, y=2) | 0.0135 | <= 0.0503 | ✅ |  |
| node NSE | A+ | node 746 (x=7, y=2) | 0.939 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 746 (x=7, y=2) | 0.00512 | <= 0.1 | ✅ | t50 CORE2D 33.8 d, PINN 33.6 d |
| node NRMSE | B-2 | node 221 (x=2, y=2) | 0.0075 | <= 0.0503 | ✅ |  |
| node NSE | B-2 | node 221 (x=2, y=2) | 0.979 | >= 0.95 | ✅ |  |
| t50 relative error | B-2 | node 221 (x=2, y=2) | 0.236 | <= 0.1 | ❌ | t50 CORE2D 4.1 d, PINN 5.1 d |
| node NRMSE | B-2 | node 431 (x=4, y=2) | 0.0102 | <= 0.0503 | ✅ |  |
| node NSE | B-2 | node 431 (x=4, y=2) | 0.981 | >= 0.95 | ✅ |  |
| t50 relative error | B-2 | node 431 (x=4, y=2) | 0.076 | <= 0.1 | ✅ | t50 CORE2D 17.7 d, PINN 16.3 d |
| node NRMSE | B-2 | node 746 (x=7, y=2) | 0.0171 | <= 0.0503 | ✅ |  |
| node NSE | B-2 | node 746 (x=7, y=2) | 0.971 | >= 0.95 | ✅ |  |
| t50 relative error | B-2 | node 746 (x=7, y=2) | 0.102 | <= 0.1 | ❌ | t50 CORE2D 38.1 d, PINN 34.2 d |
| node NRMSE | A2B | node 221 (x=2, y=2) | 0.0387 | <= 0.1 | ✅ |  |
| node NSE | A2B | node 221 (x=2, y=2) | 0.965 | >= 0.9 | ✅ |  |
| node NRMSE | A2B | node 431 (x=4, y=2) | 0.0077 | <= 0.1 | ✅ |  |
| node NSE | A2B | node 431 (x=4, y=2) | 0.996 | >= 0.9 | ✅ |  |
| node NRMSE | A2B | node 746 (x=7, y=2) | 0.0127 | <= 0.1 | ✅ |  |
| node NSE | A2B | node 746 (x=7, y=2) | 0.963 | >= 0.9 | ✅ |  |
| field NRMSE | A+ | all snapshots | 0.0306 | <= 0.0503 | ✅ |  |
| field NRMSE | B-2 | all snapshots | 0.0238 | <= 0.0503 | ✅ |  |
| field NRMSE | A2B | all snapshots | 0.0508 | <= 0.1 | ✅ |  |
| ∫ΔM relative error | A2B | t = 300 d | 0.0174 | <= 0.1 | ✅ | ∫ΔM CORE2D 2.22, PINN 2.259 |
| ΔM sign agreement | A2B | 49597 significant points | 0.999 | >= 1 | ❌ |  |
| PINN RMSE / kinetic signal | A+ | all snapshots | 0.348 | <= 0.333 | ❌ | signal = RMSE(kinetic - equilibrium) = 0.0108, PINN RMSE 0.00378 |
| PINN RMSE / kinetic signal | B-2 | all snapshots | 1.76 | <= 0.333 | ❌ | signal = RMSE(kinetic - equilibrium) = 0.00542, PINN RMSE 0.00953 |

## K3-2D

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| CORE2D discretization NRMSE (info) | A+ | K3_k1e-3_disc_t | 0.000113 |  | info | 2 x difference from base run on 65331 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K3_k1e-3_disc_t | 0.000131 |  | info | 2 x difference from base run on 65331 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | C+ | K3_k1e-3_disc_t | 8.91e-05 |  | info | 2 x difference from base run on 65331 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K3_k1e-3_disc_t | 0.000139 |  | info | 2 x difference from base run on 65331 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | CB | K3_k1e-3_disc_t | 7.16e-05 |  | info | 2 x difference from base run on 65331 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | K3_k1e-3_disc_x | 0.001 |  | info | 1 x difference from base run on 33306 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K3_k1e-3_disc_x | 0.001 |  | info | 1 x difference from base run on 33306 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | C+ | K3_k1e-3_disc_x | 0.001 |  | info | 1 x difference from base run on 33306 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K3_k1e-3_disc_x | 0.000795 |  | info | 1 x difference from base run on 33306 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | CB | K3_k1e-3_disc_x | 0.000953 |  | info | 1 x difference from base run on 33306 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | K3_k1e-3_disc_y | 0.0156 |  | info | 1 x difference from base run on 34221 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K3_k1e-3_disc_y | 0.0157 |  | info | 1 x difference from base run on 34221 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | C+ | K3_k1e-3_disc_y | 0.0156 |  | info | 1 x difference from base run on 34221 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K3_k1e-3_disc_y | 0.0059 |  | info | 1 x difference from base run on 34221 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | CB | K3_k1e-3_disc_y | 0.00656 |  | info | 1 x difference from base run on 34221 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | sum = estimate | 0.0168 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | B- | sum = estimate | 0.0168 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | C+ | sum = estimate | 0.0167 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | AB | sum = estimate | 0.00683 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | CB | sum = estimate | 0.00759 |  | info | thresholds relaxed to 3x this where larger |
| node NRMSE | A+ | node 221 (x=2, y=2) | 0.0107 | <= 0.0503 | ✅ |  |
| node NSE | A+ | node 221 (x=2, y=2) | 0.952 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 221 (x=2, y=2) | 0.0995 | <= 0.1 | ✅ | t50 CORE2D 3.9 d, PINN 4.3 d |
| node NRMSE | A+ | node 431 (x=4, y=2) | 0.0203 | <= 0.0503 | ✅ |  |
| node NSE | A+ | node 431 (x=4, y=2) | 0.907 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 431 (x=4, y=2) | 0.0463 | <= 0.1 | ✅ | t50 CORE2D 16.5 d, PINN 15.7 d |
| node NRMSE | A+ | node 746 (x=7, y=2) | 0.0304 | <= 0.0503 | ✅ |  |
| node NSE | A+ | node 746 (x=7, y=2) | 0.875 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 746 (x=7, y=2) | 0.0243 | <= 0.1 | ✅ | t50 CORE2D 36.7 d, PINN 35.8 d |
| node NRMSE | B- | node 221 (x=2, y=2) | 0.00644 | <= 0.0504 | ✅ |  |
| node NSE | B- | node 221 (x=2, y=2) | 0.985 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 221 (x=2, y=2) | 0.143 | <= 0.1 | ❌ | t50 CORE2D 4.2 d, PINN 4.8 d |
| node NRMSE | B- | node 431 (x=4, y=2) | 0.0125 | <= 0.0504 | ✅ |  |
| node NSE | B- | node 431 (x=4, y=2) | 0.974 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 431 (x=4, y=2) | 0.00764 | <= 0.1 | ✅ | t50 CORE2D 18.0 d, PINN 18.1 d |
| node NRMSE | B- | node 746 (x=7, y=2) | 0.0203 | <= 0.0504 | ✅ |  |
| node NSE | B- | node 746 (x=7, y=2) | 0.962 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 746 (x=7, y=2) | 0.0306 | <= 0.1 | ✅ | t50 CORE2D 38.5 d, PINN 37.3 d |
| node NRMSE | C+ | node 221 (x=2, y=2) | 0.0109 | <= 0.0502 | ✅ |  |
| node NSE | C+ | node 221 (x=2, y=2) | 0.923 | >= 0.95 | ❌ |  |
| t50 relative error | C+ | node 221 (x=2, y=2) | 0.412 | <= 0.1 | ❌ | t50 CORE2D 3.4 d, PINN 4.8 d |
| node NRMSE | C+ | node 431 (x=4, y=2) | 0.00856 | <= 0.0502 | ✅ |  |
| node NSE | C+ | node 431 (x=4, y=2) | 0.968 | >= 0.95 | ✅ |  |
| t50 relative error | C+ | node 431 (x=4, y=2) | 0.32 | <= 0.1 | ❌ | t50 CORE2D 15.2 d, PINN 20.1 d |
| node NRMSE | C+ | node 746 (x=7, y=2) | 0.0138 | <= 0.0502 | ✅ |  |
| node NSE | C+ | node 746 (x=7, y=2) | 0.945 | >= 0.95 | ❌ |  |
| t50 relative error | C+ | node 746 (x=7, y=2) | 0.112 | <= 0.1 | ❌ | t50 CORE2D 40.1 d, PINN 44.5 d |
| node NRMSE | AB | node 221 (x=2, y=2) | 0.0153 | <= 0.1 | ✅ |  |
| node NSE | AB | node 221 (x=2, y=2) | 0.997 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 431 (x=4, y=2) | 0.0314 | <= 0.1 | ✅ |  |
| node NSE | AB | node 431 (x=4, y=2) | 0.979 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 746 (x=7, y=2) | 0.0529 | <= 0.1 | ✅ |  |
| node NSE | AB | node 746 (x=7, y=2) | 0.918 | >= 0.9 | ✅ |  |
| node NRMSE | CB | node 221 (x=2, y=2) | 0.0264 | <= 0.1 | ✅ |  |
| node NSE | CB | node 221 (x=2, y=2) | 0.981 | >= 0.9 | ✅ |  |
| node NRMSE | CB | node 431 (x=4, y=2) | 0.00575 | <= 0.1 | ✅ |  |
| node NSE | CB | node 431 (x=4, y=2) | 0.996 | >= 0.9 | ✅ |  |
| node NRMSE | CB | node 746 (x=7, y=2) | 0.00504 | <= 0.1 | ✅ |  |
| node NSE | CB | node 746 (x=7, y=2) | 0.971 | >= 0.9 | ✅ |  |
| field NRMSE | A+ | all snapshots | 0.0333 | <= 0.0503 | ✅ |  |
| field NRMSE | B- | all snapshots | 0.0278 | <= 0.0504 | ✅ |  |
| field NRMSE | C+ | all snapshots | 0.0263 | <= 0.0502 | ✅ |  |
| field NRMSE | AB | all snapshots | 0.0633 | <= 0.1 | ✅ |  |
| field NRMSE | CB | all snapshots | 0.0489 | <= 0.1 | ✅ |  |
| ∫ΔM relative error | AB | t = 300 d | 0.116 | <= 0.1 | ❌ | ∫ΔM CORE2D 1.676, PINN 1.481 |
| ΔM sign agreement | AB | 54869 significant points | 0.999 | >= 1 | ❌ |  |
| ∫ΔM relative error | CB | t = 300 d | 0.0278 | <= 0.1 | ✅ | ∫ΔM CORE2D 1.221, PINN 1.254 |
| ΔM sign agreement | CB | 38551 significant points | 1 | >= 1 | ✅ |  |
| PINN RMSE / kinetic signal | A+ | all snapshots | 0.463 | <= 0.333 | ❌ | signal = RMSE(kinetic - equilibrium) = 0.0216, PINN RMSE 0.01 |
| PINN RMSE / kinetic signal | B- | all snapshots | 0.387 | <= 0.333 | ❌ | signal = RMSE(kinetic - equilibrium) = 0.0215, PINN RMSE 0.00833 |
| PINN RMSE / kinetic signal | C+ | all snapshots | 0.906 | <= 0.333 | ❌ | signal = RMSE(kinetic - equilibrium) = 0.00087, PINN RMSE 0.000788 |

## Models scored

| case | checkpoint |
|---|---|
| K1-1D-Da0.1 | mineralreaction_kin\models_K1_k1e-3_causal_then_plain_120k\model_final.pt |
| K1-1D-Da1 | mineralreaction_kin\models_K1_k1e-2_causal_then_plain_120k\model_final.pt |
| K1-1D-Da10 | mineralreaction_kin\models_K1_k1e-1_w128f16_causal_then_plain_120k\model_final.pt |
| K2-1D | mineralreaction_kin\models_K2_k1e-3_causal_then_plain_120k\model_final.pt |
| K3-1D | mineralreaction_kin\models_K3_k1e-3_causal_then_plain_120k\model_final.pt |
| K1-2D-Da0.1 | 2Dcases\kin\Case1\models_K1_k1e-3_lt1r025_causal_then_plain_120k\phase2_model.pth |
| K1-2D-Da1 | 2Dcases\kin\Case1\models_K1_k1e-2_lt1r025_causal_then_plain_120k\phase2_model.pth |
| K1-2D-Da10 | 2Dcases\kin\Case1\models_K1_k1e-1_lt1r025_causal_then_plain_120k\phase2_model.pth |
| K2-2D | 2Dcases\kin\Case2\models_K2_k1e-3_lt1r025_causal_then_plain_120k\phase2_model.pth |
| K3-2D | 2Dcases\kin\Case3\models_K3_k1e-3_lt1r025_causal_then_plain_120k\phase2_model.pth |
