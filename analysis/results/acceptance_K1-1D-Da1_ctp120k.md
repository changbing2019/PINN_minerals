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
| K1-1D-Da1 | 29 | 1 | **FAIL** |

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

## Models scored

| case | checkpoint / status |
|---|---|
| K1-1D-Da1 | mineralreaction_kin\models_K1_k1e-2_causal_then_plain_120k\model_final.pt |
