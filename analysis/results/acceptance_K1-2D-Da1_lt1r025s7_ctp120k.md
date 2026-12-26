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
| K1-2D-Da1 | 31 | 3 | **FAIL** |

## K1-2D-Da1

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| CORE2D discretization NRMSE (info) | A+ | K1_k1e-2_disc_t | 0.000135 |  | info | 2 x difference from base run on 64260 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K1_k1e-2_disc_t | 0.00011 |  | info | 2 x difference from base run on 64260 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K1_k1e-2_disc_t | 5.14e-05 |  | info | 2 x difference from base run on 64260 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | K1_k1e-2_disc_x | 0.00101 |  | info | 1 x difference from base run on 32760 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K1_k1e-2_disc_x | 0.00101 |  | info | 1 x difference from base run on 32760 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K1_k1e-2_disc_x | 0.00093 |  | info | 1 x difference from base run on 32760 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | K1_k1e-2_disc_y | 0.0158 |  | info | 1 x difference from base run on 33660 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K1_k1e-2_disc_y | 0.0158 |  | info | 1 x difference from base run on 33660 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K1_k1e-2_disc_y | 0.00654 |  | info | 1 x difference from base run on 33660 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | sum = estimate | 0.0169 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | B- | sum = estimate | 0.0169 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | AB | sum = estimate | 0.00753 |  | info | thresholds relaxed to 3x this where larger |
| node NRMSE | A+ | node 221 (x=2, y=2) | 0.0065 | <= 0.0508 | ✅ |  |
| node NSE | A+ | node 221 (x=2, y=2) | 0.987 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 221 (x=2, y=2) | 0.146 | <= 0.1 | ❌ | t50 CORE2D 4.4 d, PINN 5.1 d |
| node NRMSE | A+ | node 431 (x=4, y=2) | 0.011 | <= 0.0508 | ✅ |  |
| node NSE | A+ | node 431 (x=4, y=2) | 0.983 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 431 (x=4, y=2) | 0.0217 | <= 0.1 | ✅ | t50 CORE2D 18.2 d, PINN 17.8 d |
| node NRMSE | A+ | node 746 (x=7, y=2) | 0.0188 | <= 0.0508 | ✅ |  |
| node NSE | A+ | node 746 (x=7, y=2) | 0.974 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 746 (x=7, y=2) | 0.0325 | <= 0.1 | ✅ | t50 CORE2D 37.4 d, PINN 36.1 d |
| node NRMSE | B- | node 221 (x=2, y=2) | 0.00332 | <= 0.0507 | ✅ |  |
| node NSE | B- | node 221 (x=2, y=2) | 0.994 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 221 (x=2, y=2) | 0.0762 | <= 0.1 | ✅ | t50 CORE2D 3.6 d, PINN 3.9 d |
| node NRMSE | B- | node 431 (x=4, y=2) | 0.00677 | <= 0.0507 | ✅ |  |
| node NSE | B- | node 431 (x=4, y=2) | 0.985 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 431 (x=4, y=2) | 0.0133 | <= 0.1 | ✅ | t50 CORE2D 15.8 d, PINN 15.5 d |
| node NRMSE | B- | node 746 (x=7, y=2) | 0.0136 | <= 0.0507 | ✅ |  |
| node NSE | B- | node 746 (x=7, y=2) | 0.963 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 746 (x=7, y=2) | 0.000387 | <= 0.1 | ✅ | t50 CORE2D 38.4 d, PINN 38.4 d |
| node NRMSE | AB | node 221 (x=2, y=2) | 0.0133 | <= 0.1 | ✅ |  |
| node NSE | AB | node 221 (x=2, y=2) | 0.996 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 431 (x=4, y=2) | 0.00605 | <= 0.1 | ✅ |  |
| node NSE | AB | node 431 (x=4, y=2) | 0.997 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 746 (x=7, y=2) | 0.00476 | <= 0.1 | ✅ |  |
| node NSE | AB | node 746 (x=7, y=2) | 0.99 | >= 0.9 | ✅ |  |
| field NRMSE | A+ | snapshots t > 0 | 0.0265 | <= 0.0508 | ✅ |  |
| field NRMSE (with t = 0, info) | A+ | all snapshots | 0.0265 |  | info |  |
| field NRMSE | B- | snapshots t > 0 | 0.0241 | <= 0.0507 | ✅ |  |
| field NRMSE (with t = 0, info) | B- | all snapshots | 0.0241 |  | info |  |
| field NRMSE | AB | snapshots t > 0, without the 21 inflow nodes | 0.0213 | <= 0.1 | ✅ |  |
| field NRMSE (all nodes, info) | AB | snapshots t > 0 | 0.0471 |  | info |  |
| field NRMSE (with t = 0, info) | AB | all snapshots, without inflow nodes | 0.0212 |  | info |  |
| ∫ΔM relative error | AB | t = 300 d, x ≥ x_1 (without inflow nodes) | 0.0062 | <= 0.1 | ✅ | ∫ΔM CORE2D 7.317, PINN 7.362 |
| ∫ΔM relative error (all nodes, info) | AB | t = 300 d | 0.0138 |  | info | ∫ΔM CORE2D 7.405, PINN 7.507 |
| ΔM sign agreement | AB | 47781 significant points | 1 | >= 1 | ✅ |  |
| PINN RMSE / kinetic signal | A+ | snapshots t > 0 | 0.712 | <= 0.333 | ❌ | signal = RMSE(kinetic - equilibrium) = 0.0112, PINN RMSE 0.00795 |
| PINN RMSE / kinetic signal (with t = 0, info) | A+ | all snapshots | 0.717 |  | info | signal 0.0111, PINN RMSE 0.00794 |
| PINN RMSE / kinetic signal | B- | snapshots t > 0 | 0.647 | <= 0.333 | ❌ | signal = RMSE(kinetic - equilibrium) = 0.0112, PINN RMSE 0.00723 |
| PINN RMSE / kinetic signal (with t = 0, info) | B- | all snapshots | 0.653 |  | info | signal 0.0111, PINN RMSE 0.00723 |

## Models scored

| case | checkpoint / status |
|---|---|
| K1-2D-Da1 | ..\2Dcases\kin\Case1\models_K1_k1e-2_lt1r025s7_causal_then_plain_120k\phase2_model.pth |
