# PINN acceptance against CORE2D

Criteria (fixed in `analysis/acceptance.py`):

- `node_nrmse`: {'solute': 0.05, 'mineral': 0.1}
- `node_nse`: {'solute': 0.95, 'mineral': 0.9}
- `field_nrmse`: {'solute': 0.05, 'mineral': 0.1}
- `integral_rel_err`: 0.1
- `t50_rel_err`: 0.1
- `sign_agreement`: 1.0
- thresholds relaxed to 3× the CORE2D discretization error where that is larger
- PINN field RMSE ≤ 1/3 of the kinetic-vs-equilibrium signal

## Summary

| case | checks | failed | verdict |
|---|---|---|---|
| K1-1D-Da0.1 | 31 | 0 | **PASS** |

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

## Models scored

| case | checkpoint / status |
|---|---|
| K1-1D-Da0.1 | mineralreaction_kin\models_K1_k1e-3_causal_then_plain_120k\model_final.pt |
