# PINN acceptance against CORE2D

Criteria (fixed in `analysis/acceptance.py`):

- `node_nrmse`: {'solute': 0.05, 'mineral': 0.1}
- `node_nse`: {'solute': 0.95, 'mineral': 0.9}
- `field_nrmse`: {'solute': 0.05, 'mineral': 0.1}
- `integral_rel_err`: 0.1
- `t50_rel_err`: 0.1
- `sign_agreement`: 1.0
- thresholds relaxed to 3× the CORE2D discretization error where that is larger
- mineral field NRMSE, ∫ΔM and sign agreement are scored without CORE2D's inflow nodes (x = min x, never reacted by CORE2D); all-node values are listed as info rows
- PINN field RMSE ≤ 1/3 of the kinetic-vs-equilibrium signal

## Summary

| case | checks | failed | verdict |
|---|---|---|---|
| K1-2D-Da0.1 | 31 | 5 | **FAIL** |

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
| node NRMSE | A+ | node 221 (x=2, y=2) | 0.00724 | <= 0.0503 | ✅ |  |
| node NSE | A+ | node 221 (x=2, y=2) | 0.981 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 221 (x=2, y=2) | 0.225 | <= 0.1 | ❌ | t50 CORE2D 4.1 d, PINN 5.1 d |
| node NRMSE | A+ | node 431 (x=4, y=2) | 0.00856 | <= 0.0503 | ✅ |  |
| node NSE | A+ | node 431 (x=4, y=2) | 0.987 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 431 (x=4, y=2) | 0.0439 | <= 0.1 | ✅ | t50 CORE2D 18.0 d, PINN 18.7 d |
| node NRMSE | A+ | node 746 (x=7, y=2) | 0.0119 | <= 0.0503 | ✅ |  |
| node NSE | A+ | node 746 (x=7, y=2) | 0.986 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 746 (x=7, y=2) | 0.0279 | <= 0.1 | ✅ | t50 CORE2D 38.7 d, PINN 37.7 d |
| node NRMSE | B- | node 221 (x=2, y=2) | 0.00671 | <= 0.0503 | ✅ |  |
| node NSE | B- | node 221 (x=2, y=2) | 0.981 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 221 (x=2, y=2) | 0.157 | <= 0.1 | ❌ | t50 CORE2D 3.9 d, PINN 4.5 d |
| node NRMSE | B- | node 431 (x=4, y=2) | 0.0136 | <= 0.0503 | ✅ |  |
| node NSE | B- | node 431 (x=4, y=2) | 0.958 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 431 (x=4, y=2) | 0.00439 | <= 0.1 | ✅ | t50 CORE2D 16.4 d, PINN 16.3 d |
| node NRMSE | B- | node 746 (x=7, y=2) | 0.0242 | <= 0.0503 | ✅ |  |
| node NSE | B- | node 746 (x=7, y=2) | 0.92 | >= 0.95 | ❌ |  |
| t50 relative error | B- | node 746 (x=7, y=2) | 0.0352 | <= 0.1 | ✅ | t50 CORE2D 36.6 d, PINN 37.9 d |
| node NRMSE | AB | node 221 (x=2, y=2) | 0.0152 | <= 0.1 | ✅ |  |
| node NSE | AB | node 221 (x=2, y=2) | 0.997 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 431 (x=4, y=2) | 0.0224 | <= 0.1 | ✅ |  |
| node NSE | AB | node 431 (x=4, y=2) | 0.99 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 746 (x=7, y=2) | 0.0549 | <= 0.1 | ✅ |  |
| node NSE | AB | node 746 (x=7, y=2) | 0.919 | >= 0.9 | ✅ |  |
| field NRMSE | A+ | all snapshots | 0.0233 | <= 0.0503 | ✅ |  |
| field NRMSE | B- | all snapshots | 0.0286 | <= 0.0503 | ✅ |  |
| field NRMSE | AB | all snapshots, without the 21 inflow nodes | 0.0512 | <= 0.1 | ✅ |  |
| field NRMSE (all nodes, info) | AB | all snapshots | 0.0649 |  | info |  |
| ∫ΔM relative error | AB | t = 300 d, x ≥ x_1 (without inflow nodes) | 0.088 | <= 0.1 | ✅ | ∫ΔM CORE2D 1.743, PINN 1.589 |
| ∫ΔM relative error (all nodes, info) | AB | t = 300 d | 0.0837 |  | info | ∫ΔM CORE2D 1.753, PINN 1.606 |
| ΔM sign agreement | AB | 54958 significant points | 1 | >= 1 | ❌ |  |
| PINN RMSE / kinetic signal | A+ | all snapshots | 0.311 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.0225, PINN RMSE 0.00699 |
| PINN RMSE / kinetic signal | B- | all snapshots | 0.381 | <= 0.333 | ❌ | signal = RMSE(kinetic - equilibrium) = 0.0225, PINN RMSE 0.00857 |

## Models scored

| case | checkpoint / status |
|---|---|
| K1-2D-Da0.1 | 2Dcases\kin\Case1\models_K1_k1e-3_lt025r025_causal_then_plain_120k\phase2_model.pth |
