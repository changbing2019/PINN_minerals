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
- field NRMSE, the kinetic-signal ratio and the discretization estimate use the snapshots with t > 0 (CORE2D's t = 0 snapshot already holds inflow water on the inflow nodes); values with t = 0 are listed as info rows
- PINN field RMSE ≤ 1/3 of the kinetic-vs-equilibrium signal

## Summary

| case | checks | failed | verdict |
|---|---|---|---|
| K2-2D | 31 | 0 | **PASS** |

## K2-2D

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| CORE2D discretization NRMSE (info) | A+ | K2_k1e-3_disc_t | 0.000105 |  | info | 2 x difference from base run on 64260 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B-2 | K2_k1e-3_disc_t | 0.000124 |  | info | 2 x difference from base run on 64260 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A2B | K2_k1e-3_disc_t | 4.16e-05 |  | info | 2 x difference from base run on 64260 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | K2_k1e-3_disc_x | 0.00101 |  | info | 1 x difference from base run on 32760 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B-2 | K2_k1e-3_disc_x | 0.00101 |  | info | 1 x difference from base run on 32760 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A2B | K2_k1e-3_disc_x | 0.000886 |  | info | 1 x difference from base run on 32760 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | K2_k1e-3_disc_y | 0.0158 |  | info | 1 x difference from base run on 33660 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B-2 | K2_k1e-3_disc_y | 0.0158 |  | info | 1 x difference from base run on 33660 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A2B | K2_k1e-3_disc_y | 0.00644 |  | info | 1 x difference from base run on 33660 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | sum = estimate | 0.0169 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | B-2 | sum = estimate | 0.0169 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | A2B | sum = estimate | 0.00737 |  | info | thresholds relaxed to 3x this where larger |
| node NRMSE | A+ | node 221 (x=2, y=2) | 0.00163 | <= 0.0507 | ✅ |  |
| node NSE | A+ | node 221 (x=2, y=2) | 0.998 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 221 (x=2, y=2) | 0.00943 | <= 0.1 | ✅ | t50 CORE2D 3.4 d, PINN 3.3 d |
| node NRMSE | A+ | node 431 (x=4, y=2) | 0.00201 | <= 0.0507 | ✅ |  |
| node NSE | A+ | node 431 (x=4, y=2) | 0.998 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 431 (x=4, y=2) | 0.011 | <= 0.1 | ✅ | t50 CORE2D 13.4 d, PINN 13.6 d |
| node NRMSE | A+ | node 746 (x=7, y=2) | 0.00415 | <= 0.0507 | ✅ |  |
| node NSE | A+ | node 746 (x=7, y=2) | 0.994 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 746 (x=7, y=2) | 0.0278 | <= 0.1 | ✅ | t50 CORE2D 33.8 d, PINN 32.8 d |
| node NRMSE | B-2 | node 221 (x=2, y=2) | 0.00215 | <= 0.0507 | ✅ |  |
| node NSE | B-2 | node 221 (x=2, y=2) | 0.998 | >= 0.95 | ✅ |  |
| t50 relative error | B-2 | node 221 (x=2, y=2) | 0.0114 | <= 0.1 | ✅ | t50 CORE2D 4.1 d, PINN 4.1 d |
| node NRMSE | B-2 | node 431 (x=4, y=2) | 0.000628 | <= 0.0507 | ✅ |  |
| node NSE | B-2 | node 431 (x=4, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | B-2 | node 431 (x=4, y=2) | 0.00179 | <= 0.1 | ✅ | t50 CORE2D 17.7 d, PINN 17.6 d |
| node NRMSE | B-2 | node 746 (x=7, y=2) | 0.000585 | <= 0.0507 | ✅ |  |
| node NSE | B-2 | node 746 (x=7, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | B-2 | node 746 (x=7, y=2) | 0.00137 | <= 0.1 | ✅ | t50 CORE2D 38.1 d, PINN 38.2 d |
| node NRMSE | A2B | node 221 (x=2, y=2) | 0.000755 | <= 0.1 | ✅ |  |
| node NSE | A2B | node 221 (x=2, y=2) | 1 | >= 0.9 | ✅ |  |
| node NRMSE | A2B | node 431 (x=4, y=2) | 0.00555 | <= 0.1 | ✅ |  |
| node NSE | A2B | node 431 (x=4, y=2) | 0.998 | >= 0.9 | ✅ |  |
| node NRMSE | A2B | node 746 (x=7, y=2) | 0.00963 | <= 0.1 | ✅ |  |
| node NSE | A2B | node 746 (x=7, y=2) | 0.979 | >= 0.9 | ✅ |  |
| field NRMSE | A+ | snapshots t > 0 | 0.00587 | <= 0.0507 | ✅ |  |
| field NRMSE (with t = 0, info) | A+ | all snapshots | 0.0119 |  | info |  |
| field NRMSE | B-2 | snapshots t > 0 | 0.00398 | <= 0.0507 | ✅ |  |
| field NRMSE (with t = 0, info) | B-2 | all snapshots | 0.0111 |  | info |  |
| field NRMSE | A2B | snapshots t > 0, without the 21 inflow nodes | 0.0115 | <= 0.1 | ✅ |  |
| field NRMSE (all nodes, info) | A2B | snapshots t > 0 | 0.0132 |  | info |  |
| field NRMSE (with t = 0, info) | A2B | all snapshots, without inflow nodes | 0.0114 |  | info |  |
| ∫ΔM relative error | A2B | t = 300 d, x ≥ x_1 (without inflow nodes) | 0.0331 | <= 0.1 | ✅ | ∫ΔM CORE2D 2.197, PINN 2.27 |
| ∫ΔM relative error (all nodes, info) | A2B | t = 300 d | 0.0345 |  | info | ∫ΔM CORE2D 2.22, PINN 2.297 |
| ΔM sign agreement | A2B | 49597 significant points | 1 | >= 1 | ✅ |  |
| PINN RMSE / kinetic signal | A+ | snapshots t > 0 | 0.0664 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.0109, PINN RMSE 0.000726 |
| PINN RMSE / kinetic signal (with t = 0, info) | A+ | all snapshots | 0.135 |  | info | signal 0.0108, PINN RMSE 0.00147 |
| PINN RMSE / kinetic signal | B-2 | snapshots t > 0 | 0.291 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.00547, PINN RMSE 0.00159 |
| PINN RMSE / kinetic signal (with t = 0, info) | B-2 | all snapshots | 0.815 |  | info | signal 0.00542, PINN RMSE 0.00442 |

## Models scored

| case | checkpoint / status |
|---|---|
| K2-2D | ..\2Dcases\kin\Case2\models_K2_k1e-3_ebties7_causal_then_plain_120k\phase2_model.pth |
