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
| K1-2D-Da0.1 | 31 | 8 | **FAIL** |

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
| node NRMSE | A+ | node 221 (x=2, y=2) | 0.00938 | <= 0.0503 | ✅ |  |
| node NSE | A+ | node 221 (x=2, y=2) | 0.968 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 221 (x=2, y=2) | 0.153 | <= 0.1 | ❌ | t50 CORE2D 4.1 d, PINN 4.8 d |
| node NRMSE | A+ | node 431 (x=4, y=2) | 0.0132 | <= 0.0503 | ✅ |  |
| node NSE | A+ | node 431 (x=4, y=2) | 0.969 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 431 (x=4, y=2) | 0.0133 | <= 0.1 | ✅ | t50 CORE2D 18.0 d, PINN 17.7 d |
| node NRMSE | A+ | node 746 (x=7, y=2) | 0.0161 | <= 0.0503 | ✅ |  |
| node NSE | A+ | node 746 (x=7, y=2) | 0.975 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 746 (x=7, y=2) | 0.068 | <= 0.1 | ✅ | t50 CORE2D 38.7 d, PINN 36.1 d |
| node NRMSE | B- | node 221 (x=2, y=2) | 0.00899 | <= 0.0503 | ✅ |  |
| node NSE | B- | node 221 (x=2, y=2) | 0.966 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 221 (x=2, y=2) | 0.0879 | <= 0.1 | ✅ | t50 CORE2D 3.9 d, PINN 4.2 d |
| node NRMSE | B- | node 431 (x=4, y=2) | 0.021 | <= 0.0503 | ✅ |  |
| node NSE | B- | node 431 (x=4, y=2) | 0.899 | >= 0.95 | ❌ |  |
| t50 relative error | B- | node 431 (x=4, y=2) | 0.0674 | <= 0.1 | ✅ | t50 CORE2D 16.4 d, PINN 15.3 d |
| node NRMSE | B- | node 746 (x=7, y=2) | 0.0348 | <= 0.0503 | ✅ |  |
| node NSE | B- | node 746 (x=7, y=2) | 0.835 | >= 0.95 | ❌ |  |
| t50 relative error | B- | node 746 (x=7, y=2) | 0.0506 | <= 0.1 | ✅ | t50 CORE2D 36.6 d, PINN 34.8 d |
| node NRMSE | AB | node 221 (x=2, y=2) | 0.0176 | <= 0.1 | ✅ |  |
| node NSE | AB | node 221 (x=2, y=2) | 0.996 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 431 (x=4, y=2) | 0.0252 | <= 0.1 | ✅ |  |
| node NSE | AB | node 431 (x=4, y=2) | 0.988 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 746 (x=7, y=2) | 0.0708 | <= 0.1 | ✅ |  |
| node NSE | AB | node 746 (x=7, y=2) | 0.866 | >= 0.9 | ❌ |  |
| field NRMSE | A+ | all snapshots | 0.0259 | <= 0.0503 | ✅ |  |
| field NRMSE | B- | all snapshots | 0.0364 | <= 0.0503 | ✅ |  |
| field NRMSE | AB | all snapshots, without the 21 inflow nodes | 0.0671 | <= 0.1 | ✅ |  |
| field NRMSE (all nodes, info) | AB | all snapshots | 0.0783 |  | info |  |
| ∫ΔM relative error | AB | t = 300 d, x ≥ x_1 (without inflow nodes) | 0.137 | <= 0.1 | ❌ | ∫ΔM CORE2D 1.743, PINN 1.505 |
| ∫ΔM relative error (all nodes, info) | AB | t = 300 d | 0.132 |  | info | ∫ΔM CORE2D 1.753, PINN 1.521 |
| ΔM sign agreement | AB | 54958 significant points | 0.999 | >= 1 | ❌ |  |
| PINN RMSE / kinetic signal | A+ | all snapshots | 0.345 | <= 0.333 | ❌ | signal = RMSE(kinetic - equilibrium) = 0.0225, PINN RMSE 0.00777 |
| PINN RMSE / kinetic signal | B- | all snapshots | 0.485 | <= 0.333 | ❌ | signal = RMSE(kinetic - equilibrium) = 0.0225, PINN RMSE 0.0109 |

## Models scored

| case | checkpoint / status |
|---|---|
| K1-2D-Da0.1 | 2Dcases\kin\Case1\models_K1_k1e-3_lt025r01_causal_then_plain_120k\phase2_model.pth |
