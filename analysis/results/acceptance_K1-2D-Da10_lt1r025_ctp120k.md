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
| K1-2D-Da10 | 29 | 7 | **FAIL** |

## K1-2D-Da10

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| CORE2D discretization NRMSE (info) | A+ | K1_k1e-1_disc_t | 0.000153 |  | info | 2 x difference from base run on 64260 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K1_k1e-1_disc_t | 9.08e-05 |  | info | 2 x difference from base run on 64260 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K1_k1e-1_disc_t | 3.49e-05 |  | info | 2 x difference from base run on 64260 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | K1_k1e-1_disc_x | 0.00102 |  | info | 1 x difference from base run on 32760 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K1_k1e-1_disc_x | 0.001 |  | info | 1 x difference from base run on 32760 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K1_k1e-1_disc_x | 0.00133 |  | info | 1 x difference from base run on 32760 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | K1_k1e-1_disc_y | 0.0158 |  | info | 1 x difference from base run on 33660 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K1_k1e-1_disc_y | 0.0158 |  | info | 1 x difference from base run on 33660 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K1_k1e-1_disc_y | 0.00804 |  | info | 1 x difference from base run on 33660 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | sum = estimate | 0.017 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | B- | sum = estimate | 0.0169 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | AB | sum = estimate | 0.0094 |  | info | thresholds relaxed to 3x this where larger |
| node NRMSE | A+ | node 221 (x=2, y=2) | 0.00903 | <= 0.0509 | ✅ |  |
| node NSE | A+ | node 221 (x=2, y=2) | 0.978 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 221 (x=2, y=2) | 0.191 | <= 0.1 | ❌ | t50 CORE2D 4.0 d, PINN 4.8 d |
| node NRMSE | A+ | node 431 (x=4, y=2) | 0.0103 | <= 0.0509 | ✅ |  |
| node NSE | A+ | node 431 (x=4, y=2) | 0.986 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 431 (x=4, y=2) | 0.0158 | <= 0.1 | ✅ | t50 CORE2D 16.0 d, PINN 15.7 d |
| node NRMSE | A+ | node 746 (x=7, y=2) | 0.0185 | <= 0.0509 | ✅ |  |
| node NSE | A+ | node 746 (x=7, y=2) | 0.976 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 746 (x=7, y=2) | 0.102 | <= 0.1 | ❌ | t50 CORE2D 35.6 d, PINN 32.0 d |
| node NRMSE | B- | node 221 (x=2, y=2) | 0.00397 | <= 0.0506 | ✅ |  |
| node NSE | B- | node 221 (x=2, y=2) | 0.99 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 221 (x=2, y=2) | 0.21 | <= 0.1 | ❌ | t50 CORE2D 4.0 d, PINN 4.9 d |
| node NRMSE | B- | node 431 (x=4, y=2) | 0.00711 | <= 0.0506 | ✅ |  |
| node NSE | B- | node 431 (x=4, y=2) | 0.982 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 431 (x=4, y=2) | 0.0147 | <= 0.1 | ✅ | t50 CORE2D 19.5 d, PINN 19.3 d |
| node NRMSE | B- | node 746 (x=7, y=2) | 0.0124 | <= 0.0506 | ✅ |  |
| node NSE | B- | node 746 (x=7, y=2) | 0.967 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 746 (x=7, y=2) | 0.0559 | <= 0.1 | ✅ | t50 CORE2D 41.9 d, PINN 39.5 d |
| node NRMSE | AB | node 221 (x=2, y=2) | 0.0123 | <= 0.1 | ✅ |  |
| node NSE | AB | node 221 (x=2, y=2) | 0.973 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 431 (x=4, y=2) | 0.00388 | <= 0.1 | ✅ |  |
| node NRMSE | AB | node 746 (x=7, y=2) | 0.000382 | <= 0.1 | ✅ |  |
| field NRMSE | A+ | snapshots t > 0 | 0.0287 | <= 0.0509 | ✅ |  |
| field NRMSE (with t = 0, info) | A+ | all snapshots | 0.0287 |  | info |  |
| field NRMSE | B- | snapshots t > 0 | 0.0278 | <= 0.0506 | ✅ |  |
| field NRMSE (with t = 0, info) | B- | all snapshots | 0.0279 |  | info |  |
| field NRMSE | AB | snapshots t > 0, without the 21 inflow nodes | 0.0366 | <= 0.1 | ✅ |  |
| field NRMSE (all nodes, info) | AB | snapshots t > 0 | 0.0671 |  | info |  |
| field NRMSE (with t = 0, info) | AB | all snapshots, without inflow nodes | 0.0363 |  | info |  |
| ∫ΔM relative error | AB | t = 300 d, x ≥ x_1 (without inflow nodes) | 0.192 | <= 0.1 | ❌ | ∫ΔM CORE2D 15.54, PINN 18.52 |
| ∫ΔM relative error (all nodes, info) | AB | t = 300 d | 0.27 |  | info | ∫ΔM CORE2D 16.19, PINN 20.56 |
| ΔM sign agreement | AB | 13664 significant points | 0.99 | >= 1 | ❌ |  |
| PINN RMSE / kinetic signal | A+ | snapshots t > 0 | 2.04 | <= 0.333 | ❌ | signal = RMSE(kinetic - equilibrium) = 0.00423, PINN RMSE 0.00861 |
| PINN RMSE / kinetic signal (with t = 0, info) | A+ | all snapshots | 2.05 |  | info | signal 0.00419, PINN RMSE 0.00861 |
| PINN RMSE / kinetic signal | B- | snapshots t > 0 | 1.97 | <= 0.333 | ❌ | signal = RMSE(kinetic - equilibrium) = 0.00423, PINN RMSE 0.00835 |
| PINN RMSE / kinetic signal (with t = 0, info) | B- | all snapshots | 1.99 |  | info | signal 0.00419, PINN RMSE 0.00836 |

## Models scored

| case | checkpoint / status |
|---|---|
| K1-2D-Da10 | ..\2Dcases\kin\Case1\models_K1_k1e-1_lt1r025_causal_then_plain_120k\phase2_model.pth |
