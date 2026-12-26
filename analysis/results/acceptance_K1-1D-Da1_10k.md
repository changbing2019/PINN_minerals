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
| K1-1D-Da1 | 29 | 4 | **FAIL** |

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
| node NRMSE | A+ | node 21 (x=2) | 0.0212 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 21 (x=2) | 0.958 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 21 (x=2) | 0.256 | <= 0.1 | ❌ | t50 CORE2D 10.9 d, PINN 13.7 d |
| node NRMSE | A+ | node 42 (x=4) | 0.0112 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 42 (x=4) | 0.99 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 42 (x=4) | 0.0911 | <= 0.1 | ✅ | t50 CORE2D 27.7 d, PINN 30.3 d |
| node NRMSE | A+ | node 71 (x=7) | 0.00767 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 71 (x=7) | 0.996 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 71 (x=7) | 0.024 | <= 0.1 | ✅ | t50 CORE2D 58.1 d, PINN 59.5 d |
| node NRMSE | B- | node 21 (x=2) | 0.0188 | <= 0.05 | ✅ |  |
| node NSE | B- | node 21 (x=2) | 0.547 | >= 0.95 | ❌ |  |
| t50 relative error | B- | node 21 (x=2) | 0.48 | <= 0.1 | ❌ | t50 CORE2D 6.4 d, PINN 9.5 d |
| node NRMSE | B- | node 42 (x=4) | 0.00744 | <= 0.05 | ✅ |  |
| node NSE | B- | node 42 (x=4) | 0.941 | >= 0.95 | ❌ |  |
| node NRMSE | B- | node 71 (x=7) | 0.0061 | <= 0.05 | ✅ |  |
| node NSE | B- | node 71 (x=7) | 0.993 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 71 (x=7) | 0.0324 | <= 0.1 | ✅ | t50 CORE2D 70.4 d, PINN 68.1 d |
| node NRMSE | AB | node 21 (x=2) | 0.00696 | <= 0.1 | ✅ |  |
| node NSE | AB | node 21 (x=2) | 0.998 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 42 (x=4) | 0.00129 | <= 0.1 | ✅ |  |
| node NSE | AB | node 42 (x=4) | 1 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 71 (x=7) | 0.00071 | <= 0.1 | ✅ |  |
| field NRMSE | A+ | all snapshots | 0.02 | <= 0.05 | ✅ |  |
| field NRMSE | B- | all snapshots | 0.0179 | <= 0.05 | ✅ |  |
| field NRMSE | AB | all snapshots | 0.0856 | <= 0.1 | ✅ |  |
| ∫ΔM relative error | AB | t = 300 d | 0.0301 | <= 0.1 | ✅ | ∫ΔM CORE2D -5.028, PINN -5.179 |
| ΔM sign agreement | AB | 1428 significant points | 1 | >= 1 | ✅ |  |
| PINN RMSE / kinetic signal | A+ | all snapshots | 0.0944 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.0423, PINN RMSE 0.004 |
| PINN RMSE / kinetic signal | B- | all snapshots | 0.0548 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.0423, PINN RMSE 0.00232 |

## Models scored

| case | checkpoint / status |
|---|---|
| K1-1D-Da1 | mineralreaction_kin\models_K1_k1e-2\model_final.pt |
