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
| K3-2D | 51 | 11 | **FAIL** |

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
| node NRMSE | A+ | node 221 (x=2, y=2) | 0.00942 | <= 0.0503 | ✅ |  |
| node NSE | A+ | node 221 (x=2, y=2) | 0.963 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 221 (x=2, y=2) | 0.22 | <= 0.1 | ❌ | t50 CORE2D 3.9 d, PINN 4.8 d |
| node NRMSE | A+ | node 431 (x=4, y=2) | 0.0145 | <= 0.0503 | ✅ |  |
| node NSE | A+ | node 431 (x=4, y=2) | 0.952 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 431 (x=4, y=2) | 0.00234 | <= 0.1 | ✅ | t50 CORE2D 16.5 d, PINN 16.4 d |
| node NRMSE | A+ | node 746 (x=7, y=2) | 0.021 | <= 0.0503 | ✅ |  |
| node NSE | A+ | node 746 (x=7, y=2) | 0.94 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 746 (x=7, y=2) | 0.0155 | <= 0.1 | ✅ | t50 CORE2D 36.7 d, PINN 37.3 d |
| node NRMSE | B- | node 221 (x=2, y=2) | 0.00751 | <= 0.0504 | ✅ |  |
| node NSE | B- | node 221 (x=2, y=2) | 0.98 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 221 (x=2, y=2) | 0.203 | <= 0.1 | ❌ | t50 CORE2D 4.2 d, PINN 5.1 d |
| node NRMSE | B- | node 431 (x=4, y=2) | 0.00988 | <= 0.0504 | ✅ |  |
| node NSE | B- | node 431 (x=4, y=2) | 0.984 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 431 (x=4, y=2) | 0.0118 | <= 0.1 | ✅ | t50 CORE2D 18.0 d, PINN 17.8 d |
| node NRMSE | B- | node 746 (x=7, y=2) | 0.0171 | <= 0.0504 | ✅ |  |
| node NSE | B- | node 746 (x=7, y=2) | 0.973 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 746 (x=7, y=2) | 0.00161 | <= 0.1 | ✅ | t50 CORE2D 38.5 d, PINN 38.4 d |
| node NRMSE | C+ | node 221 (x=2, y=2) | 0.0141 | <= 0.0502 | ✅ |  |
| node NSE | C+ | node 221 (x=2, y=2) | 0.869 | >= 0.95 | ❌ |  |
| t50 relative error | C+ | node 221 (x=2, y=2) | 0.475 | <= 0.1 | ❌ | t50 CORE2D 3.4 d, PINN 5.0 d |
| node NRMSE | C+ | node 431 (x=4, y=2) | 0.00675 | <= 0.0502 | ✅ |  |
| node NSE | C+ | node 431 (x=4, y=2) | 0.98 | >= 0.95 | ✅ |  |
| t50 relative error | C+ | node 431 (x=4, y=2) | 0.212 | <= 0.1 | ❌ | t50 CORE2D 15.2 d, PINN 18.5 d |
| node NRMSE | C+ | node 746 (x=7, y=2) | 0.0123 | <= 0.0502 | ✅ |  |
| node NSE | C+ | node 746 (x=7, y=2) | 0.956 | >= 0.95 | ✅ |  |
| t50 relative error | C+ | node 746 (x=7, y=2) | 0.129 | <= 0.1 | ❌ | t50 CORE2D 40.1 d, PINN 45.2 d |
| node NRMSE | AB | node 221 (x=2, y=2) | 0.0294 | <= 0.1 | ✅ |  |
| node NSE | AB | node 221 (x=2, y=2) | 0.988 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 431 (x=4, y=2) | 0.0273 | <= 0.1 | ✅ |  |
| node NSE | AB | node 431 (x=4, y=2) | 0.984 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 746 (x=7, y=2) | 0.0348 | <= 0.1 | ✅ |  |
| node NSE | AB | node 746 (x=7, y=2) | 0.964 | >= 0.9 | ✅ |  |
| node NRMSE | CB | node 221 (x=2, y=2) | 0.0357 | <= 0.1 | ✅ |  |
| node NSE | CB | node 221 (x=2, y=2) | 0.966 | >= 0.9 | ✅ |  |
| node NRMSE | CB | node 431 (x=4, y=2) | 0.00455 | <= 0.1 | ✅ |  |
| node NSE | CB | node 431 (x=4, y=2) | 0.997 | >= 0.9 | ✅ |  |
| node NRMSE | CB | node 746 (x=7, y=2) | 0.00801 | <= 0.1 | ✅ |  |
| node NSE | CB | node 746 (x=7, y=2) | 0.927 | >= 0.9 | ✅ |  |
| field NRMSE | A+ | all snapshots | 0.0271 | <= 0.0503 | ✅ |  |
| field NRMSE | B- | all snapshots | 0.0263 | <= 0.0504 | ✅ |  |
| field NRMSE | C+ | all snapshots | 0.0269 | <= 0.0502 | ✅ |  |
| field NRMSE | AB | all snapshots, without the 21 inflow nodes | 0.0373 | <= 0.1 | ✅ |  |
| field NRMSE (all nodes, info) | AB | all snapshots | 0.0534 |  | info |  |
| field NRMSE | CB | all snapshots, without the 21 inflow nodes | 0.0272 | <= 0.1 | ✅ |  |
| field NRMSE (all nodes, info) | CB | all snapshots | 0.0498 |  | info |  |
| ∫ΔM relative error | AB | t = 300 d, x ≥ x_1 (without inflow nodes) | 0.0824 | <= 0.1 | ✅ | ∫ΔM CORE2D 1.666, PINN 1.529 |
| ∫ΔM relative error (all nodes, info) | AB | t = 300 d | 0.0804 |  | info | ∫ΔM CORE2D 1.676, PINN 1.541 |
| ΔM sign agreement | AB | 54869 significant points | 0.999 | >= 1 | ❌ |  |
| ∫ΔM relative error | CB | t = 300 d, x ≥ x_1 (without inflow nodes) | 0.00347 | <= 0.1 | ✅ | ∫ΔM CORE2D 1.203, PINN 1.207 |
| ∫ΔM relative error (all nodes, info) | CB | t = 300 d | 0.016 |  | info | ∫ΔM CORE2D 1.221, PINN 1.24 |
| ΔM sign agreement | CB | 38551 significant points | 1 | >= 1 | ✅ |  |
| PINN RMSE / kinetic signal | A+ | all snapshots | 0.376 | <= 0.333 | ❌ | signal = RMSE(kinetic - equilibrium) = 0.0216, PINN RMSE 0.00812 |
| PINN RMSE / kinetic signal | B- | all snapshots | 0.367 | <= 0.333 | ❌ | signal = RMSE(kinetic - equilibrium) = 0.0215, PINN RMSE 0.0079 |
| PINN RMSE / kinetic signal | C+ | all snapshots | 0.927 | <= 0.333 | ❌ | signal = RMSE(kinetic - equilibrium) = 0.00087, PINN RMSE 0.000807 |

## Models scored

| case | checkpoint / status |
|---|---|
| K3-2D | 2Dcases\kin\Case3\models_K3_k1e-3_lt1r1s7_causal_then_plain_120k\phase2_model.pth |
