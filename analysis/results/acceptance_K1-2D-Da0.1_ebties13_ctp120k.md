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
| K1-2D-Da0.1 | 31 | 0 | **PASS** |

## K1-2D-Da0.1

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| CORE2D discretization NRMSE (info) | A+ | K1_k1e-3_disc_t | 0.000124 |  | info | 2 x difference from base run on 64260 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K1_k1e-3_disc_t | 0.000118 |  | info | 2 x difference from base run on 64260 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K1_k1e-3_disc_t | 0.000105 |  | info | 2 x difference from base run on 64260 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | K1_k1e-3_disc_x | 0.00101 |  | info | 1 x difference from base run on 32760 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K1_k1e-3_disc_x | 0.00101 |  | info | 1 x difference from base run on 32760 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K1_k1e-3_disc_x | 0.000792 |  | info | 1 x difference from base run on 32760 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | K1_k1e-3_disc_y | 0.0158 |  | info | 1 x difference from base run on 33660 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K1_k1e-3_disc_y | 0.0158 |  | info | 1 x difference from base run on 33660 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K1_k1e-3_disc_y | 0.0059 |  | info | 1 x difference from base run on 33660 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | sum = estimate | 0.0169 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | B- | sum = estimate | 0.0169 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | AB | sum = estimate | 0.00679 |  | info | thresholds relaxed to 3x this where larger |
| node NRMSE | A+ | node 221 (x=2, y=2) | 0.00224 | <= 0.0507 | ✅ |  |
| node NSE | A+ | node 221 (x=2, y=2) | 0.998 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 221 (x=2, y=2) | 0.011 | <= 0.1 | ✅ | t50 CORE2D 4.1 d, PINN 4.1 d |
| node NRMSE | A+ | node 431 (x=4, y=2) | 0.000865 | <= 0.0507 | ✅ |  |
| node NSE | A+ | node 431 (x=4, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 431 (x=4, y=2) | 0.0021 | <= 0.1 | ✅ | t50 CORE2D 18.0 d, PINN 17.9 d |
| node NRMSE | A+ | node 746 (x=7, y=2) | 0.00105 | <= 0.0507 | ✅ |  |
| node NSE | A+ | node 746 (x=7, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 746 (x=7, y=2) | 0.000745 | <= 0.1 | ✅ | t50 CORE2D 38.7 d, PINN 38.7 d |
| node NRMSE | B- | node 221 (x=2, y=2) | 0.00191 | <= 0.0507 | ✅ |  |
| node NSE | B- | node 221 (x=2, y=2) | 0.998 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 221 (x=2, y=2) | 0.0107 | <= 0.1 | ✅ | t50 CORE2D 3.9 d, PINN 3.9 d |
| node NRMSE | B- | node 431 (x=4, y=2) | 0.000479 | <= 0.0507 | ✅ |  |
| node NSE | B- | node 431 (x=4, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 431 (x=4, y=2) | 0.000224 | <= 0.1 | ✅ | t50 CORE2D 16.4 d, PINN 16.4 d |
| node NRMSE | B- | node 746 (x=7, y=2) | 0.00113 | <= 0.0507 | ✅ |  |
| node NSE | B- | node 746 (x=7, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 746 (x=7, y=2) | 0.00245 | <= 0.1 | ✅ | t50 CORE2D 36.6 d, PINN 36.5 d |
| node NRMSE | AB | node 221 (x=2, y=2) | 0.000746 | <= 0.1 | ✅ |  |
| node NSE | AB | node 221 (x=2, y=2) | 1 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 431 (x=4, y=2) | 0.00192 | <= 0.1 | ✅ |  |
| node NSE | AB | node 431 (x=4, y=2) | 1 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 746 (x=7, y=2) | 0.00506 | <= 0.1 | ✅ |  |
| node NSE | AB | node 746 (x=7, y=2) | 0.999 | >= 0.9 | ✅ |  |
| field NRMSE | A+ | snapshots t > 0 | 0.00405 | <= 0.0507 | ✅ |  |
| field NRMSE (with t = 0, info) | A+ | all snapshots | 0.0111 |  | info |  |
| field NRMSE | B- | snapshots t > 0 | 0.00408 | <= 0.0507 | ✅ |  |
| field NRMSE (with t = 0, info) | B- | all snapshots | 0.0111 |  | info |  |
| field NRMSE | AB | snapshots t > 0, without the 21 inflow nodes | 0.0066 | <= 0.1 | ✅ |  |
| field NRMSE (all nodes, info) | AB | snapshots t > 0 | 0.0108 |  | info |  |
| field NRMSE (with t = 0, info) | AB | all snapshots, without inflow nodes | 0.00655 |  | info |  |
| ∫ΔM relative error | AB | t = 300 d, x ≥ x_1 (without inflow nodes) | 0.00842 | <= 0.1 | ✅ | ∫ΔM CORE2D 1.743, PINN 1.758 |
| ∫ΔM relative error (all nodes, info) | AB | t = 300 d | 0.00937 |  | info | ∫ΔM CORE2D 1.753, PINN 1.769 |
| ΔM sign agreement | AB | 54958 significant points | 1 | >= 1 | ✅ |  |
| PINN RMSE / kinetic signal | A+ | snapshots t > 0 | 0.0536 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.0227, PINN RMSE 0.00122 |
| PINN RMSE / kinetic signal (with t = 0, info) | A+ | all snapshots | 0.148 |  | info | signal 0.0225, PINN RMSE 0.00333 |
| PINN RMSE / kinetic signal | B- | snapshots t > 0 | 0.054 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.0227, PINN RMSE 0.00123 |
| PINN RMSE / kinetic signal (with t = 0, info) | B- | all snapshots | 0.148 |  | info | signal 0.0225, PINN RMSE 0.00333 |

## Models scored

| case | checkpoint / status |
|---|---|
| K1-2D-Da0.1 | ..\2Dcases\kin\Case1\models_K1_k1e-3_ebties13_causal_then_plain_120k\phase2_model.pth |
