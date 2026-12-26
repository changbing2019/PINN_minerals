# Kinetic PINNs (causal -> plain, 120k) against CORE2D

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
| K1-1D-Da0.1 | 31 | 0 | **PASS** |
| K1-1D-Da1 | 29 | 1 | **FAIL** |
| K1-1D-Da10 | 28 | 0 | **PASS** |
| K1-2D-Da0.1 | 31 | 0 | **PASS** |
| K1-2D-Da1 | 31 | 0 | **PASS** |
| K1-2D-Da10 | 29 | 0 | **PASS** |
| K2-1D | 31 | 0 | **PASS** |
| K2-2D | 31 | 0 | **PASS** |
| K3-1D | 50 | 0 | **PASS** |
| K3-2D | 51 | 1 | **FAIL** |

## K1-1D-Da0.1

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| CORE2D discretization NRMSE (info) | A+ | K1_k1e-3_disc_t | 0.000487 |  | info | 2 x difference from base run on 3060 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K1_k1e-3_disc_t | 0.00061 |  | info | 2 x difference from base run on 3060 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K1_k1e-3_disc_t | 8.5e-05 |  | info | 2 x difference from base run on 3060 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | K1_k1e-3_disc_x | 0.000342 |  | info | 2 x difference from base run on 3060 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K1_k1e-3_disc_x | 0.000441 |  | info | 2 x difference from base run on 3060 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K1_k1e-3_disc_x | 7.12e-05 |  | info | 2 x difference from base run on 3060 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | sum = estimate | 0.000829 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | B- | sum = estimate | 0.00105 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | AB | sum = estimate | 0.000156 |  | info | thresholds relaxed to 3x this where larger |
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
| field NRMSE | A+ | snapshots t > 0 | 0.0112 | <= 0.05 | ✅ |  |
| field NRMSE (with t = 0, info) | A+ | all snapshots | 0.0113 |  | info |  |
| field NRMSE | B- | snapshots t > 0 | 0.0109 | <= 0.05 | ✅ |  |
| field NRMSE (with t = 0, info) | B- | all snapshots | 0.0109 |  | info |  |
| field NRMSE | AB | snapshots t > 0, without the 1 inflow node | 0.00611 | <= 0.1 | ✅ |  |
| field NRMSE (all nodes, info) | AB | snapshots t > 0 | 0.083 |  | info |  |
| field NRMSE (with t = 0, info) | AB | all snapshots, without inflow nodes | 0.00606 |  | info |  |
| ∫ΔM relative error | AB | t = 300 d, x ≥ x_1 (without inflow nodes) | 0.00719 | <= 0.1 | ✅ | ∫ΔM CORE2D -1.452, PINN -1.441 |
| ∫ΔM relative error (all nodes, info) | AB | t = 300 d | 0.00713 |  | info | ∫ΔM CORE2D -1.473, PINN -1.483 |
| ΔM sign agreement | AB | 2462 significant points | 1 | >= 1 | ✅ |  |
| PINN RMSE / kinetic signal | A+ | snapshots t > 0 | 0.0239 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.0936, PINN RMSE 0.00224 |
| PINN RMSE / kinetic signal (with t = 0, info) | A+ | all snapshots | 0.0242 |  | info | signal 0.0929, PINN RMSE 0.00225 |
| PINN RMSE / kinetic signal | B- | snapshots t > 0 | 0.0116 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.0936, PINN RMSE 0.00109 |
| PINN RMSE / kinetic signal (with t = 0, info) | B- | all snapshots | 0.0118 |  | info | signal 0.0929, PINN RMSE 0.00109 |

## K1-1D-Da1

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| CORE2D discretization NRMSE (info) | A+ | K1_k1e-2_disc_t | 0.000365 |  | info | 2 x difference from base run on 3060 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K1_k1e-2_disc_t | 0.000331 |  | info | 2 x difference from base run on 3060 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K1_k1e-2_disc_t | 3e-05 |  | info | 2 x difference from base run on 3060 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | K1_k1e-2_disc_x | 0.000392 |  | info | 2 x difference from base run on 3060 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K1_k1e-2_disc_x | 0.000576 |  | info | 2 x difference from base run on 3060 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K1_k1e-2_disc_x | 0.000182 |  | info | 2 x difference from base run on 3060 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | sum = estimate | 0.000757 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | B- | sum = estimate | 0.000908 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | AB | sum = estimate | 0.000212 |  | info | thresholds relaxed to 3x this where larger |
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
| field NRMSE | A+ | snapshots t > 0 | 0.0049 | <= 0.05 | ✅ |  |
| field NRMSE (with t = 0, info) | A+ | all snapshots | 0.00524 |  | info |  |
| field NRMSE | B- | snapshots t > 0 | 0.00272 | <= 0.05 | ✅ |  |
| field NRMSE (with t = 0, info) | B- | all snapshots | 0.00334 |  | info |  |
| field NRMSE | AB | snapshots t > 0, without the 1 inflow node | 0.000905 | <= 0.1 | ✅ |  |
| field NRMSE (all nodes, info) | AB | snapshots t > 0 | 0.0871 |  | info |  |
| field NRMSE (with t = 0, info) | AB | all snapshots, without inflow nodes | 0.000897 |  | info |  |
| ∫ΔM relative error | AB | t = 300 d, x ≥ x_1 (without inflow nodes) | 0.00379 | <= 0.1 | ✅ | ∫ΔM CORE2D -4.831, PINN -4.812 |
| ∫ΔM relative error (all nodes, info) | AB | t = 300 d | 0.038 |  | info | ∫ΔM CORE2D -5.028, PINN -5.219 |
| ΔM sign agreement | AB | 1428 significant points | 1 | >= 1 | ✅ |  |
| PINN RMSE / kinetic signal | A+ | snapshots t > 0 | 0.023 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.0427, PINN RMSE 0.00098 |
| PINN RMSE / kinetic signal (with t = 0, info) | A+ | all snapshots | 0.0248 |  | info | signal 0.0423, PINN RMSE 0.00105 |
| PINN RMSE / kinetic signal | B- | snapshots t > 0 | 0.00825 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.0427, PINN RMSE 0.000352 |
| PINN RMSE / kinetic signal (with t = 0, info) | B- | all snapshots | 0.0102 |  | info | signal 0.0423, PINN RMSE 0.000433 |

## K1-1D-Da10

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| CORE2D discretization NRMSE (info) | A+ | K1_k1e-1_disc_t | 0.000307 |  | info | 2 x difference from base run on 3060 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K1_k1e-1_disc_t | 0.000283 |  | info | 2 x difference from base run on 3060 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K1_k1e-1_disc_t | 1.04e-05 |  | info | 2 x difference from base run on 3060 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | K1_k1e-1_disc_x | 0.000936 |  | info | 2 x difference from base run on 3060 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K1_k1e-1_disc_x | 0.00142 |  | info | 2 x difference from base run on 3060 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K1_k1e-1_disc_x | 0.00127 |  | info | 2 x difference from base run on 3060 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | sum = estimate | 0.00124 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | B- | sum = estimate | 0.0017 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | AB | sum = estimate | 0.00128 |  | info | thresholds relaxed to 3x this where larger |
| node NRMSE | A+ | node 21 (x=2) | 0.00713 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 21 (x=2) | 0.987 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 21 (x=2) | 0.0789 | <= 0.1 | ✅ | t50 CORE2D 12.9 d, PINN 13.9 d |
| node NRMSE | A+ | node 42 (x=4) | 0.00378 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 42 (x=4) | 0.998 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 42 (x=4) | 0.0377 | <= 0.1 | ✅ | t50 CORE2D 31.7 d, PINN 32.9 d |
| node NRMSE | A+ | node 71 (x=7) | 0.00237 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 71 (x=7) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 71 (x=7) | 0.0132 | <= 0.1 | ✅ | t50 CORE2D 60.5 d, PINN 59.7 d |
| node NRMSE | B- | node 21 (x=2) | 0.00412 | <= 0.05 | ✅ |  |
| node NSE | B- | node 21 (x=2) | 0.991 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 21 (x=2) | 0.0292 | <= 0.1 | ✅ | t50 CORE2D 15.4 d, PINN 15.8 d |
| node NRMSE | B- | node 42 (x=4) | 0.00261 | <= 0.05 | ✅ |  |
| node NSE | B- | node 42 (x=4) | 0.998 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 42 (x=4) | 0.0341 | <= 0.1 | ✅ | t50 CORE2D 33.5 d, PINN 34.6 d |
| node NRMSE | B- | node 71 (x=7) | 0.0017 | <= 0.05 | ✅ |  |
| node NSE | B- | node 71 (x=7) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 71 (x=7) | 0.0151 | <= 0.1 | ✅ | t50 CORE2D 63.4 d, PINN 62.4 d |
| node NRMSE | AB | node 21 (x=2) | 0.000998 | <= 0.1 | ✅ |  |
| node NRMSE | AB | node 42 (x=4) | 0.000251 | <= 0.1 | ✅ |  |
| node NRMSE | AB | node 71 (x=7) | 0.000562 | <= 0.1 | ✅ |  |
| field NRMSE | A+ | snapshots t > 0 | 0.0135 | <= 0.05 | ✅ |  |
| field NRMSE (with t = 0, info) | A+ | all snapshots | 0.0163 |  | info |  |
| field NRMSE | B- | snapshots t > 0 | 0.00838 | <= 0.05 | ✅ |  |
| field NRMSE (with t = 0, info) | B- | all snapshots | 0.0131 |  | info |  |
| field NRMSE | AB | snapshots t > 0, without the 1 inflow node | 0.00257 | <= 0.1 | ✅ |  |
| field NRMSE (all nodes, info) | AB | snapshots t > 0 | 0.109 |  | info |  |
| field NRMSE (with t = 0, info) | AB | all snapshots, without inflow nodes | 0.00255 |  | info |  |
| ∫ΔM relative error | AB | t = 300 d, x ≥ x_1 (without inflow nodes) | 5.15e-05 | <= 0.1 | ✅ | ∫ΔM CORE2D -8.131, PINN -8.131 |
| ∫ΔM relative error (all nodes, info) | AB | t = 300 d | 0.21 |  | info | ∫ΔM CORE2D -9.663, PINN -11.7 |
| ΔM sign agreement | AB | 345 significant points | 1 | >= 1 | ✅ |  |
| PINN RMSE / kinetic signal | A+ | snapshots t > 0 | 0.161 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.0167, PINN RMSE 0.00269 |
| PINN RMSE / kinetic signal (with t = 0, info) | A+ | all snapshots | 0.197 |  | info | signal 0.0166, PINN RMSE 0.00327 |
| PINN RMSE / kinetic signal | B- | snapshots t > 0 | 0.066 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.0167, PINN RMSE 0.0011 |
| PINN RMSE / kinetic signal (with t = 0, info) | B- | all snapshots | 0.104 |  | info | signal 0.0166, PINN RMSE 0.00173 |

## K2-1D

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| CORE2D discretization NRMSE (info) | A+ | K2_k1e-3_disc_t | 0.000812 |  | info | 2 x difference from base run on 3060 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B-2 | K2_k1e-3_disc_t | 0.00045 |  | info | 2 x difference from base run on 3060 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A2B | K2_k1e-3_disc_t | 9.77e-05 |  | info | 2 x difference from base run on 3060 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | K2_k1e-3_disc_x | 0.000576 |  | info | 2 x difference from base run on 3060 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B-2 | K2_k1e-3_disc_x | 0.000304 |  | info | 2 x difference from base run on 3060 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A2B | K2_k1e-3_disc_x | 9.04e-05 |  | info | 2 x difference from base run on 3060 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | sum = estimate | 0.00139 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | B-2 | sum = estimate | 0.000754 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | A2B | sum = estimate | 0.000188 |  | info | thresholds relaxed to 3x this where larger |
| node NRMSE | A+ | node 21 (x=2) | 0.00152 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 21 (x=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 21 (x=2) | 0.0295 | <= 0.1 | ✅ | t50 CORE2D 27.6 d, PINN 28.4 d |
| node NRMSE | A+ | node 42 (x=4) | 0.00185 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 42 (x=4) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 42 (x=4) | 0.00466 | <= 0.1 | ✅ | t50 CORE2D 48.2 d, PINN 48.4 d |
| node NRMSE | A+ | node 71 (x=7) | 0.00415 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 71 (x=7) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 71 (x=7) | 0.00798 | <= 0.1 | ✅ | t50 CORE2D 79.6 d, PINN 80.2 d |
| node NRMSE | B-2 | node 21 (x=2) | 0.00483 | <= 0.05 | ✅ |  |
| node NSE | B-2 | node 21 (x=2) | 0.999 | >= 0.95 | ✅ |  |
| t50 relative error | B-2 | node 21 (x=2) | 0.0295 | <= 0.1 | ✅ | t50 CORE2D 13.3 d, PINN 13.7 d |
| node NRMSE | B-2 | node 42 (x=4) | 0.00344 | <= 0.05 | ✅ |  |
| node NSE | B-2 | node 42 (x=4) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | B-2 | node 42 (x=4) | 0.0129 | <= 0.1 | ✅ | t50 CORE2D 31.5 d, PINN 31.9 d |
| node NRMSE | B-2 | node 71 (x=7) | 0.00366 | <= 0.05 | ✅ |  |
| node NSE | B-2 | node 71 (x=7) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | B-2 | node 71 (x=7) | 0.00973 | <= 0.1 | ✅ | t50 CORE2D 60.1 d, PINN 60.7 d |
| node NRMSE | A2B | node 21 (x=2) | 0.00159 | <= 0.1 | ✅ |  |
| node NSE | A2B | node 21 (x=2) | 1 | >= 0.9 | ✅ |  |
| node NRMSE | A2B | node 42 (x=4) | 0.000956 | <= 0.1 | ✅ |  |
| node NSE | A2B | node 42 (x=4) | 1 | >= 0.9 | ✅ |  |
| node NRMSE | A2B | node 71 (x=7) | 0.0012 | <= 0.1 | ✅ |  |
| node NSE | A2B | node 71 (x=7) | 1 | >= 0.9 | ✅ |  |
| field NRMSE | A+ | snapshots t > 0 | 0.0115 | <= 0.05 | ✅ |  |
| field NRMSE (with t = 0, info) | A+ | all snapshots | 0.0114 |  | info |  |
| field NRMSE | B-2 | snapshots t > 0 | 0.0114 | <= 0.05 | ✅ |  |
| field NRMSE (with t = 0, info) | B-2 | all snapshots | 0.0115 |  | info |  |
| field NRMSE | A2B | snapshots t > 0, without the 1 inflow node | 0.00496 | <= 0.1 | ✅ |  |
| field NRMSE (all nodes, info) | A2B | snapshots t > 0 | 0.084 |  | info |  |
| field NRMSE (with t = 0, info) | A2B | all snapshots, without inflow nodes | 0.00492 |  | info |  |
| ∫ΔM relative error | A2B | t = 300 d, x ≥ x_1 (without inflow nodes) | 0.00887 | <= 0.1 | ✅ | ∫ΔM CORE2D -1.094, PINN -1.084 |
| ∫ΔM relative error (all nodes, info) | A2B | t = 300 d | 0.0128 |  | info | ∫ΔM CORE2D -1.118, PINN -1.132 |
| ΔM sign agreement | A2B | 2183 significant points | 1 | >= 1 | ✅ |  |
| PINN RMSE / kinetic signal | A+ | snapshots t > 0 | 0.0207 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.0405, PINN RMSE 0.000838 |
| PINN RMSE / kinetic signal (with t = 0, info) | A+ | all snapshots | 0.0207 |  | info | signal 0.0402, PINN RMSE 0.000831 |
| PINN RMSE / kinetic signal | B-2 | snapshots t > 0 | 0.226 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.0203, PINN RMSE 0.00457 |
| PINN RMSE / kinetic signal (with t = 0, info) | B-2 | all snapshots | 0.228 |  | info | signal 0.0201, PINN RMSE 0.00458 |

## K3-1D

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| CORE2D discretization NRMSE (info) | A+ | K3_k1e-3_disc_t | 0.000457 |  | info | 2 x difference from base run on 3060 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K3_k1e-3_disc_t | 0.000507 |  | info | 2 x difference from base run on 3060 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | C+ | K3_k1e-3_disc_t | 0.00047 |  | info | 2 x difference from base run on 3060 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K3_k1e-3_disc_t | 0.000297 |  | info | 2 x difference from base run on 3060 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | CB | K3_k1e-3_disc_t | 0.000137 |  | info | 2 x difference from base run on 3060 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | K3_k1e-3_disc_x | 0.000338 |  | info | 2 x difference from base run on 3060 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K3_k1e-3_disc_x | 0.00041 |  | info | 2 x difference from base run on 3060 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | C+ | K3_k1e-3_disc_x | 0.000282 |  | info | 2 x difference from base run on 3060 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K3_k1e-3_disc_x | 0.000227 |  | info | 2 x difference from base run on 3060 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | CB | K3_k1e-3_disc_x | 0.000562 |  | info | 2 x difference from base run on 3060 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | sum = estimate | 0.000795 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | B- | sum = estimate | 0.000917 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | C+ | sum = estimate | 0.000753 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | AB | sum = estimate | 0.000524 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | CB | sum = estimate | 0.000699 |  | info | thresholds relaxed to 3x this where larger |
| node NRMSE | A+ | node 21 (x=2) | 0.00371 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 21 (x=2) | 0.999 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 21 (x=2) | 0.0257 | <= 0.1 | ✅ | t50 CORE2D 15.1 d, PINN 15.5 d |
| node NRMSE | A+ | node 42 (x=4) | 0.00318 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 42 (x=4) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 42 (x=4) | 0.0179 | <= 0.1 | ✅ | t50 CORE2D 35.0 d, PINN 35.6 d |
| node NRMSE | A+ | node 71 (x=7) | 0.00437 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 71 (x=7) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 71 (x=7) | 0.0111 | <= 0.1 | ✅ | t50 CORE2D 63.9 d, PINN 64.6 d |
| node NRMSE | B- | node 21 (x=2) | 0.00796 | <= 0.05 | ✅ |  |
| node NSE | B- | node 21 (x=2) | 0.997 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 21 (x=2) | 0.0668 | <= 0.1 | ✅ | t50 CORE2D 10.1 d, PINN 10.7 d |
| node NRMSE | B- | node 42 (x=4) | 0.00713 | <= 0.05 | ✅ |  |
| node NSE | B- | node 42 (x=4) | 0.999 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 42 (x=4) | 0.0299 | <= 0.1 | ✅ | t50 CORE2D 22.3 d, PINN 22.9 d |
| node NRMSE | B- | node 71 (x=7) | 0.00652 | <= 0.05 | ✅ |  |
| node NSE | B- | node 71 (x=7) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 71 (x=7) | 0.0176 | <= 0.1 | ✅ | t50 CORE2D 43.0 d, PINN 43.8 d |
| node NRMSE | C+ | node 21 (x=2) | 0.00469 | <= 0.05 | ✅ |  |
| node NSE | C+ | node 21 (x=2) | 0.999 | >= 0.95 | ✅ |  |
| t50 relative error | C+ | node 21 (x=2) | 0.0226 | <= 0.1 | ✅ | t50 CORE2D 16.6 d, PINN 17.0 d |
| node NRMSE | C+ | node 42 (x=4) | 0.00328 | <= 0.05 | ✅ |  |
| node NSE | C+ | node 42 (x=4) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | C+ | node 42 (x=4) | 0.00818 | <= 0.1 | ✅ | t50 CORE2D 40.8 d, PINN 41.2 d |
| node NRMSE | C+ | node 71 (x=7) | 0.0045 | <= 0.05 | ✅ |  |
| node NSE | C+ | node 71 (x=7) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | C+ | node 71 (x=7) | 0.008 | <= 0.1 | ✅ | t50 CORE2D 75.8 d, PINN 76.4 d |
| node NRMSE | AB | node 21 (x=2) | 0.00131 | <= 0.1 | ✅ |  |
| node NSE | AB | node 21 (x=2) | 1 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 42 (x=4) | 0.00406 | <= 0.1 | ✅ |  |
| node NSE | AB | node 42 (x=4) | 1 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 71 (x=7) | 0.00189 | <= 0.1 | ✅ |  |
| node NSE | AB | node 71 (x=7) | 1 | >= 0.9 | ✅ |  |
| node NRMSE | CB | node 21 (x=2) | 0.0017 | <= 0.1 | ✅ |  |
| node NSE | CB | node 21 (x=2) | 0.999 | >= 0.9 | ✅ |  |
| node NRMSE | CB | node 42 (x=4) | 0.000765 | <= 0.1 | ✅ |  |
| node NSE | CB | node 42 (x=4) | 0.999 | >= 0.9 | ✅ |  |
| node NRMSE | CB | node 71 (x=7) | 0.000427 | <= 0.1 | ✅ |  |
| field NRMSE | A+ | snapshots t > 0 | 0.0116 | <= 0.05 | ✅ |  |
| field NRMSE (with t = 0, info) | A+ | all snapshots | 0.0115 |  | info |  |
| field NRMSE | B- | snapshots t > 0 | 0.0133 | <= 0.05 | ✅ |  |
| field NRMSE (with t = 0, info) | B- | all snapshots | 0.0134 |  | info |  |
| field NRMSE | C+ | snapshots t > 0 | 0.0138 | <= 0.05 | ✅ |  |
| field NRMSE (with t = 0, info) | C+ | all snapshots | 0.0138 |  | info |  |
| field NRMSE | AB | snapshots t > 0, without the 1 inflow node | 0.00778 | <= 0.1 | ✅ |  |
| field NRMSE (all nodes, info) | AB | snapshots t > 0 | 0.0663 |  | info |  |
| field NRMSE (with t = 0, info) | AB | all snapshots, without inflow nodes | 0.00772 |  | info |  |
| field NRMSE | CB | snapshots t > 0, without the 1 inflow node | 0.00224 | <= 0.1 | ✅ |  |
| field NRMSE (all nodes, info) | CB | snapshots t > 0 | 0.0997 |  | info |  |
| field NRMSE (with t = 0, info) | CB | all snapshots, without inflow nodes | 0.00223 |  | info |  |
| ∫ΔM relative error | AB | t = 300 d, x ≥ x_1 (without inflow nodes) | 0.00578 | <= 0.1 | ✅ | ∫ΔM CORE2D -2.377, PINN -2.363 |
| ∫ΔM relative error (all nodes, info) | AB | t = 300 d | 0.00298 |  | info | ∫ΔM CORE2D -2.399, PINN -2.406 |
| ΔM sign agreement | AB | 2553 significant points | 1 | >= 1 | ✅ |  |
| ∫ΔM relative error | CB | t = 300 d, x ≥ x_1 (without inflow nodes) | 0.00165 | <= 0.1 | ✅ | ∫ΔM CORE2D 7.874, PINN 7.887 |
| ∫ΔM relative error (all nodes, info) | CB | t = 300 d | 0.0666 |  | info | ∫ΔM CORE2D 8.321, PINN 8.875 |
| ΔM sign agreement | CB | 1992 significant points | 1 | >= 1 | ✅ |  |
| PINN RMSE / kinetic signal | A+ | snapshots t > 0 | 0.00296 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.718, PINN RMSE 0.00212 |
| PINN RMSE / kinetic signal (with t = 0, info) | A+ | all snapshots | 0.00297 |  | info | signal 0.712, PINN RMSE 0.00212 |
| PINN RMSE / kinetic signal | B- | snapshots t > 0 | 0.105 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.061, PINN RMSE 0.00641 |
| PINN RMSE / kinetic signal (with t = 0, info) | B- | all snapshots | 0.107 |  | info | signal 0.0605, PINN RMSE 0.00646 |
| PINN RMSE / kinetic signal | C+ | snapshots t > 0 | 0.0205 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.662, PINN RMSE 0.0135 |
| PINN RMSE / kinetic signal (with t = 0, info) | C+ | all snapshots | 0.0206 |  | info | signal 0.657, PINN RMSE 0.0135 |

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
| node NRMSE | A+ | node 221 (x=2, y=2) | 0.00228 | <= 0.0507 | ✅ |  |
| node NSE | A+ | node 221 (x=2, y=2) | 0.998 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 221 (x=2, y=2) | 0.00744 | <= 0.1 | ✅ | t50 CORE2D 4.1 d, PINN 4.1 d |
| node NRMSE | A+ | node 431 (x=4, y=2) | 0.000811 | <= 0.0507 | ✅ |  |
| node NSE | A+ | node 431 (x=4, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 431 (x=4, y=2) | 0.000794 | <= 0.1 | ✅ | t50 CORE2D 18.0 d, PINN 17.9 d |
| node NRMSE | A+ | node 746 (x=7, y=2) | 0.000875 | <= 0.0507 | ✅ |  |
| node NSE | A+ | node 746 (x=7, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 746 (x=7, y=2) | 0.00463 | <= 0.1 | ✅ | t50 CORE2D 38.7 d, PINN 38.6 d |
| node NRMSE | B- | node 221 (x=2, y=2) | 0.00187 | <= 0.0507 | ✅ |  |
| node NSE | B- | node 221 (x=2, y=2) | 0.999 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 221 (x=2, y=2) | 0.0137 | <= 0.1 | ✅ | t50 CORE2D 3.9 d, PINN 3.9 d |
| node NRMSE | B- | node 431 (x=4, y=2) | 0.000259 | <= 0.0507 | ✅ |  |
| node NSE | B- | node 431 (x=4, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 431 (x=4, y=2) | 0.00163 | <= 0.1 | ✅ | t50 CORE2D 16.4 d, PINN 16.4 d |
| node NRMSE | B- | node 746 (x=7, y=2) | 0.000935 | <= 0.0507 | ✅ |  |
| node NSE | B- | node 746 (x=7, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 746 (x=7, y=2) | 0.002 | <= 0.1 | ✅ | t50 CORE2D 36.6 d, PINN 36.7 d |
| node NRMSE | AB | node 221 (x=2, y=2) | 0.000898 | <= 0.1 | ✅ |  |
| node NSE | AB | node 221 (x=2, y=2) | 1 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 431 (x=4, y=2) | 0.00155 | <= 0.1 | ✅ |  |
| node NSE | AB | node 431 (x=4, y=2) | 1 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 746 (x=7, y=2) | 0.00391 | <= 0.1 | ✅ |  |
| node NSE | AB | node 746 (x=7, y=2) | 1 | >= 0.9 | ✅ |  |
| field NRMSE | A+ | snapshots t > 0 | 0.00402 | <= 0.0507 | ✅ |  |
| field NRMSE (with t = 0, info) | A+ | all snapshots | 0.0111 |  | info |  |
| field NRMSE | B- | snapshots t > 0 | 0.00405 | <= 0.0507 | ✅ |  |
| field NRMSE (with t = 0, info) | B- | all snapshots | 0.0111 |  | info |  |
| field NRMSE | AB | snapshots t > 0, without the 21 inflow nodes | 0.00592 | <= 0.1 | ✅ |  |
| field NRMSE (all nodes, info) | AB | snapshots t > 0 | 0.00967 |  | info |  |
| field NRMSE (with t = 0, info) | AB | all snapshots, without inflow nodes | 0.00587 |  | info |  |
| ∫ΔM relative error | AB | t = 300 d, x ≥ x_1 (without inflow nodes) | 0.00896 | <= 0.1 | ✅ | ∫ΔM CORE2D 1.743, PINN 1.758 |
| ∫ΔM relative error (all nodes, info) | AB | t = 300 d | 0.00984 |  | info | ∫ΔM CORE2D 1.753, PINN 1.77 |
| ΔM sign agreement | AB | 54958 significant points | 1 | >= 1 | ✅ |  |
| PINN RMSE / kinetic signal | A+ | snapshots t > 0 | 0.0531 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.0227, PINN RMSE 0.0012 |
| PINN RMSE / kinetic signal (with t = 0, info) | A+ | all snapshots | 0.148 |  | info | signal 0.0225, PINN RMSE 0.00332 |
| PINN RMSE / kinetic signal | B- | snapshots t > 0 | 0.0535 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.0227, PINN RMSE 0.00121 |
| PINN RMSE / kinetic signal (with t = 0, info) | B- | all snapshots | 0.148 |  | info | signal 0.0225, PINN RMSE 0.00332 |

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
| node NRMSE | A+ | node 221 (x=2, y=2) | 0.00213 | <= 0.0508 | ✅ |  |
| node NSE | A+ | node 221 (x=2, y=2) | 0.999 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 221 (x=2, y=2) | 0.0097 | <= 0.1 | ✅ | t50 CORE2D 4.4 d, PINN 4.4 d |
| node NRMSE | A+ | node 431 (x=4, y=2) | 0.000488 | <= 0.0508 | ✅ |  |
| node NSE | A+ | node 431 (x=4, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 431 (x=4, y=2) | 0.00513 | <= 0.1 | ✅ | t50 CORE2D 18.2 d, PINN 18.1 d |
| node NRMSE | A+ | node 746 (x=7, y=2) | 0.000355 | <= 0.0508 | ✅ |  |
| node NSE | A+ | node 746 (x=7, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 746 (x=7, y=2) | 0.00356 | <= 0.1 | ✅ | t50 CORE2D 37.4 d, PINN 37.2 d |
| node NRMSE | B- | node 221 (x=2, y=2) | 0.00198 | <= 0.0507 | ✅ |  |
| node NSE | B- | node 221 (x=2, y=2) | 0.998 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 221 (x=2, y=2) | 0.0152 | <= 0.1 | ✅ | t50 CORE2D 3.6 d, PINN 3.6 d |
| node NRMSE | B- | node 431 (x=4, y=2) | 0.000364 | <= 0.0507 | ✅ |  |
| node NSE | B- | node 431 (x=4, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 431 (x=4, y=2) | 0.00329 | <= 0.1 | ✅ | t50 CORE2D 15.8 d, PINN 15.8 d |
| node NRMSE | B- | node 746 (x=7, y=2) | 0.000371 | <= 0.0507 | ✅ |  |
| node NSE | B- | node 746 (x=7, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 746 (x=7, y=2) | 0.00308 | <= 0.1 | ✅ | t50 CORE2D 38.4 d, PINN 38.5 d |
| node NRMSE | AB | node 221 (x=2, y=2) | 0.000917 | <= 0.1 | ✅ |  |
| node NSE | AB | node 221 (x=2, y=2) | 1 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 431 (x=4, y=2) | 0.000341 | <= 0.1 | ✅ |  |
| node NSE | AB | node 431 (x=4, y=2) | 1 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 746 (x=7, y=2) | 0.000517 | <= 0.1 | ✅ |  |
| node NSE | AB | node 746 (x=7, y=2) | 1 | >= 0.9 | ✅ |  |
| field NRMSE | A+ | snapshots t > 0 | 0.00397 | <= 0.0508 | ✅ |  |
| field NRMSE (with t = 0, info) | A+ | all snapshots | 0.0111 |  | info |  |
| field NRMSE | B- | snapshots t > 0 | 0.00397 | <= 0.0507 | ✅ |  |
| field NRMSE (with t = 0, info) | B- | all snapshots | 0.011 |  | info |  |
| field NRMSE | AB | snapshots t > 0, without the 21 inflow nodes | 0.00463 | <= 0.1 | ✅ |  |
| field NRMSE (all nodes, info) | AB | snapshots t > 0 | 0.00886 |  | info |  |
| field NRMSE (with t = 0, info) | AB | all snapshots, without inflow nodes | 0.00459 |  | info |  |
| ∫ΔM relative error | AB | t = 300 d, x ≥ x_1 (without inflow nodes) | 0.00506 | <= 0.1 | ✅ | ∫ΔM CORE2D 7.317, PINN 7.354 |
| ∫ΔM relative error (all nodes, info) | AB | t = 300 d | 0.00721 |  | info | ∫ΔM CORE2D 7.405, PINN 7.458 |
| ΔM sign agreement | AB | 47781 significant points | 1 | >= 1 | ✅ |  |
| PINN RMSE / kinetic signal | A+ | snapshots t > 0 | 0.107 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.0112, PINN RMSE 0.00119 |
| PINN RMSE / kinetic signal (with t = 0, info) | A+ | all snapshots | 0.3 |  | info | signal 0.0111, PINN RMSE 0.00332 |
| PINN RMSE / kinetic signal | B- | snapshots t > 0 | 0.106 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.0112, PINN RMSE 0.00119 |
| PINN RMSE / kinetic signal (with t = 0, info) | B- | all snapshots | 0.299 |  | info | signal 0.0111, PINN RMSE 0.00331 |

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
| node NRMSE | A+ | node 221 (x=2, y=2) | 0.00218 | <= 0.0509 | ✅ |  |
| node NSE | A+ | node 221 (x=2, y=2) | 0.999 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 221 (x=2, y=2) | 5.7e-05 | <= 0.1 | ✅ | t50 CORE2D 4.0 d, PINN 4.0 d |
| node NRMSE | A+ | node 431 (x=4, y=2) | 0.000435 | <= 0.0509 | ✅ |  |
| node NSE | A+ | node 431 (x=4, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 431 (x=4, y=2) | 0.00137 | <= 0.1 | ✅ | t50 CORE2D 16.0 d, PINN 16.0 d |
| node NRMSE | A+ | node 746 (x=7, y=2) | 0.000156 | <= 0.0509 | ✅ |  |
| node NSE | A+ | node 746 (x=7, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 746 (x=7, y=2) | 0.00273 | <= 0.1 | ✅ | t50 CORE2D 35.6 d, PINN 35.5 d |
| node NRMSE | B- | node 221 (x=2, y=2) | 0.00196 | <= 0.0506 | ✅ |  |
| node NSE | B- | node 221 (x=2, y=2) | 0.998 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 221 (x=2, y=2) | 0.025 | <= 0.1 | ✅ | t50 CORE2D 4.0 d, PINN 3.9 d |
| node NRMSE | B- | node 431 (x=4, y=2) | 0.000315 | <= 0.0506 | ✅ |  |
| node NSE | B- | node 431 (x=4, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 431 (x=4, y=2) | 0.00338 | <= 0.1 | ✅ | t50 CORE2D 19.5 d, PINN 19.6 d |
| node NRMSE | B- | node 746 (x=7, y=2) | 0.000131 | <= 0.0506 | ✅ |  |
| node NSE | B- | node 746 (x=7, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 746 (x=7, y=2) | 0.00174 | <= 0.1 | ✅ | t50 CORE2D 41.9 d, PINN 41.9 d |
| node NRMSE | AB | node 221 (x=2, y=2) | 0.000844 | <= 0.1 | ✅ |  |
| node NSE | AB | node 221 (x=2, y=2) | 1 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 431 (x=4, y=2) | 0.000117 | <= 0.1 | ✅ |  |
| node NRMSE | AB | node 746 (x=7, y=2) | 0.000284 | <= 0.1 | ✅ |  |
| field NRMSE | A+ | snapshots t > 0 | 0.00398 | <= 0.0509 | ✅ |  |
| field NRMSE (with t = 0, info) | A+ | all snapshots | 0.011 |  | info |  |
| field NRMSE | B- | snapshots t > 0 | 0.00396 | <= 0.0506 | ✅ |  |
| field NRMSE (with t = 0, info) | B- | all snapshots | 0.0111 |  | info |  |
| field NRMSE | AB | snapshots t > 0, without the 21 inflow nodes | 0.0068 | <= 0.1 | ✅ |  |
| field NRMSE (all nodes, info) | AB | snapshots t > 0 | 0.0179 |  | info |  |
| field NRMSE (with t = 0, info) | AB | all snapshots, without inflow nodes | 0.00674 |  | info |  |
| ∫ΔM relative error | AB | t = 300 d, x ≥ x_1 (without inflow nodes) | 0.0367 | <= 0.1 | ✅ | ∫ΔM CORE2D 15.54, PINN 16.11 |
| ∫ΔM relative error (all nodes, info) | AB | t = 300 d | 0.051 |  | info | ∫ΔM CORE2D 16.19, PINN 17.02 |
| ΔM sign agreement | AB | 13664 significant points | 1 | >= 1 | ✅ |  |
| PINN RMSE / kinetic signal | A+ | snapshots t > 0 | 0.282 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.00423, PINN RMSE 0.00119 |
| PINN RMSE / kinetic signal (with t = 0, info) | A+ | all snapshots | 0.784 |  | info | signal 0.00419, PINN RMSE 0.00329 |
| PINN RMSE / kinetic signal | B- | snapshots t > 0 | 0.281 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.00423, PINN RMSE 0.00119 |
| PINN RMSE / kinetic signal (with t = 0, info) | B- | all snapshots | 0.797 |  | info | signal 0.00419, PINN RMSE 0.00334 |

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
| node NRMSE | A+ | node 221 (x=2, y=2) | 0.00148 | <= 0.0507 | ✅ |  |
| node NSE | A+ | node 221 (x=2, y=2) | 0.999 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 221 (x=2, y=2) | 0.000588 | <= 0.1 | ✅ | t50 CORE2D 3.4 d, PINN 3.4 d |
| node NRMSE | A+ | node 431 (x=4, y=2) | 0.0024 | <= 0.0507 | ✅ |  |
| node NSE | A+ | node 431 (x=4, y=2) | 0.997 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 431 (x=4, y=2) | 0.0414 | <= 0.1 | ✅ | t50 CORE2D 13.4 d, PINN 14.0 d |
| node NRMSE | A+ | node 746 (x=7, y=2) | 0.00458 | <= 0.0507 | ✅ |  |
| node NSE | A+ | node 746 (x=7, y=2) | 0.993 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 746 (x=7, y=2) | 0.0191 | <= 0.1 | ✅ | t50 CORE2D 33.8 d, PINN 33.1 d |
| node NRMSE | B-2 | node 221 (x=2, y=2) | 0.00221 | <= 0.0507 | ✅ |  |
| node NSE | B-2 | node 221 (x=2, y=2) | 0.998 | >= 0.95 | ✅ |  |
| t50 relative error | B-2 | node 221 (x=2, y=2) | 0.0134 | <= 0.1 | ✅ | t50 CORE2D 4.1 d, PINN 4.1 d |
| node NRMSE | B-2 | node 431 (x=4, y=2) | 0.000735 | <= 0.0507 | ✅ |  |
| node NSE | B-2 | node 431 (x=4, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | B-2 | node 431 (x=4, y=2) | 0.00528 | <= 0.1 | ✅ | t50 CORE2D 17.7 d, PINN 17.6 d |
| node NRMSE | B-2 | node 746 (x=7, y=2) | 0.000665 | <= 0.0507 | ✅ |  |
| node NSE | B-2 | node 746 (x=7, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | B-2 | node 746 (x=7, y=2) | 0.000441 | <= 0.1 | ✅ | t50 CORE2D 38.1 d, PINN 38.1 d |
| node NRMSE | A2B | node 221 (x=2, y=2) | 0.00241 | <= 0.1 | ✅ |  |
| node NSE | A2B | node 221 (x=2, y=2) | 1 | >= 0.9 | ✅ |  |
| node NRMSE | A2B | node 431 (x=4, y=2) | 0.00659 | <= 0.1 | ✅ |  |
| node NSE | A2B | node 431 (x=4, y=2) | 0.997 | >= 0.9 | ✅ |  |
| node NRMSE | A2B | node 746 (x=7, y=2) | 0.0109 | <= 0.1 | ✅ |  |
| node NSE | A2B | node 746 (x=7, y=2) | 0.973 | >= 0.9 | ✅ |  |
| field NRMSE | A+ | snapshots t > 0 | 0.00614 | <= 0.0507 | ✅ |  |
| field NRMSE (with t = 0, info) | A+ | all snapshots | 0.012 |  | info |  |
| field NRMSE | B-2 | snapshots t > 0 | 0.004 | <= 0.0507 | ✅ |  |
| field NRMSE (with t = 0, info) | B-2 | all snapshots | 0.0111 |  | info |  |
| field NRMSE | A2B | snapshots t > 0, without the 21 inflow nodes | 0.0123 | <= 0.1 | ✅ |  |
| field NRMSE (all nodes, info) | A2B | snapshots t > 0 | 0.0139 |  | info |  |
| field NRMSE (with t = 0, info) | A2B | all snapshots, without inflow nodes | 0.0122 |  | info |  |
| ∫ΔM relative error | A2B | t = 300 d, x ≥ x_1 (without inflow nodes) | 0.0412 | <= 0.1 | ✅ | ∫ΔM CORE2D 2.197, PINN 2.288 |
| ∫ΔM relative error (all nodes, info) | A2B | t = 300 d | 0.0425 |  | info | ∫ΔM CORE2D 2.22, PINN 2.315 |
| ΔM sign agreement | A2B | 49597 significant points | 1 | >= 1 | ✅ |  |
| PINN RMSE / kinetic signal | A+ | snapshots t > 0 | 0.0693 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.0109, PINN RMSE 0.000758 |
| PINN RMSE / kinetic signal (with t = 0, info) | A+ | all snapshots | 0.137 |  | info | signal 0.0108, PINN RMSE 0.00148 |
| PINN RMSE / kinetic signal | B-2 | snapshots t > 0 | 0.292 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.00547, PINN RMSE 0.0016 |
| PINN RMSE / kinetic signal (with t = 0, info) | B-2 | all snapshots | 0.816 |  | info | signal 0.00542, PINN RMSE 0.00442 |

## K3-2D

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| CORE2D discretization NRMSE (info) | A+ | K3_k1e-3_disc_t | 0.000114 |  | info | 2 x difference from base run on 64260 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K3_k1e-3_disc_t | 0.000132 |  | info | 2 x difference from base run on 64260 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | C+ | K3_k1e-3_disc_t | 8.98e-05 |  | info | 2 x difference from base run on 64260 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K3_k1e-3_disc_t | 0.00014 |  | info | 2 x difference from base run on 64260 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | CB | K3_k1e-3_disc_t | 7.22e-05 |  | info | 2 x difference from base run on 64260 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | K3_k1e-3_disc_x | 0.00101 |  | info | 1 x difference from base run on 32760 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K3_k1e-3_disc_x | 0.00101 |  | info | 1 x difference from base run on 32760 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | C+ | K3_k1e-3_disc_x | 0.00101 |  | info | 1 x difference from base run on 32760 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K3_k1e-3_disc_x | 0.000802 |  | info | 1 x difference from base run on 32760 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | CB | K3_k1e-3_disc_x | 0.000961 |  | info | 1 x difference from base run on 32760 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | K3_k1e-3_disc_y | 0.0158 |  | info | 1 x difference from base run on 33660 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | B- | K3_k1e-3_disc_y | 0.0158 |  | info | 1 x difference from base run on 33660 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | C+ | K3_k1e-3_disc_y | 0.0158 |  | info | 1 x difference from base run on 33660 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | AB | K3_k1e-3_disc_y | 0.00595 |  | info | 1 x difference from base run on 33660 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | CB | K3_k1e-3_disc_y | 0.00662 |  | info | 1 x difference from base run on 33660 shared points (Richardson, first order) |
| CORE2D discretization NRMSE (info) | A+ | sum = estimate | 0.0169 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | B- | sum = estimate | 0.0169 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | C+ | sum = estimate | 0.0169 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | AB | sum = estimate | 0.00689 |  | info | thresholds relaxed to 3x this where larger |
| CORE2D discretization NRMSE (info) | CB | sum = estimate | 0.00765 |  | info | thresholds relaxed to 3x this where larger |
| node NRMSE | A+ | node 221 (x=2, y=2) | 0.00202 | <= 0.0507 | ✅ |  |
| node NSE | A+ | node 221 (x=2, y=2) | 0.998 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 221 (x=2, y=2) | 0.00919 | <= 0.1 | ✅ | t50 CORE2D 3.9 d, PINN 3.9 d |
| node NRMSE | A+ | node 431 (x=4, y=2) | 0.000391 | <= 0.0507 | ✅ |  |
| node NSE | A+ | node 431 (x=4, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 431 (x=4, y=2) | 0.00497 | <= 0.1 | ✅ | t50 CORE2D 16.5 d, PINN 16.6 d |
| node NRMSE | A+ | node 746 (x=7, y=2) | 0.000946 | <= 0.0507 | ✅ |  |
| node NSE | A+ | node 746 (x=7, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | A+ | node 746 (x=7, y=2) | 0.00528 | <= 0.1 | ✅ | t50 CORE2D 36.7 d, PINN 36.9 d |
| node NRMSE | B- | node 221 (x=2, y=2) | 0.00225 | <= 0.0508 | ✅ |  |
| node NSE | B- | node 221 (x=2, y=2) | 0.998 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 221 (x=2, y=2) | 0.0144 | <= 0.1 | ✅ | t50 CORE2D 4.2 d, PINN 4.1 d |
| node NRMSE | B- | node 431 (x=4, y=2) | 0.000889 | <= 0.0508 | ✅ |  |
| node NSE | B- | node 431 (x=4, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 431 (x=4, y=2) | 0.0103 | <= 0.1 | ✅ | t50 CORE2D 18.0 d, PINN 17.8 d |
| node NRMSE | B- | node 746 (x=7, y=2) | 0.00101 | <= 0.0508 | ✅ |  |
| node NSE | B- | node 746 (x=7, y=2) | 1 | >= 0.95 | ✅ |  |
| t50 relative error | B- | node 746 (x=7, y=2) | 0.00456 | <= 0.1 | ✅ | t50 CORE2D 38.5 d, PINN 38.3 d |
| node NRMSE | C+ | node 221 (x=2, y=2) | 0.00144 | <= 0.0506 | ✅ |  |
| node NSE | C+ | node 221 (x=2, y=2) | 0.999 | >= 0.95 | ✅ |  |
| t50 relative error | C+ | node 221 (x=2, y=2) | 6.78e-05 | <= 0.1 | ✅ | t50 CORE2D 3.4 d, PINN 3.4 d |
| node NRMSE | C+ | node 431 (x=4, y=2) | 0.00187 | <= 0.0506 | ✅ |  |
| node NSE | C+ | node 431 (x=4, y=2) | 0.998 | >= 0.95 | ✅ |  |
| t50 relative error | C+ | node 431 (x=4, y=2) | 0.0521 | <= 0.1 | ✅ | t50 CORE2D 15.2 d, PINN 16.0 d |
| node NRMSE | C+ | node 746 (x=7, y=2) | 0.00246 | <= 0.0506 | ✅ |  |
| node NSE | C+ | node 746 (x=7, y=2) | 0.998 | >= 0.95 | ✅ |  |
| t50 relative error | C+ | node 746 (x=7, y=2) | 0.0417 | <= 0.1 | ✅ | t50 CORE2D 40.1 d, PINN 38.4 d |
| node NRMSE | AB | node 221 (x=2, y=2) | 0.000801 | <= 0.1 | ✅ |  |
| node NSE | AB | node 221 (x=2, y=2) | 1 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 431 (x=4, y=2) | 0.00112 | <= 0.1 | ✅ |  |
| node NSE | AB | node 431 (x=4, y=2) | 1 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 746 (x=7, y=2) | 0.00309 | <= 0.1 | ✅ |  |
| node NSE | AB | node 746 (x=7, y=2) | 1 | >= 0.9 | ✅ |  |
| node NRMSE | CB | node 221 (x=2, y=2) | 0.00432 | <= 0.1 | ✅ |  |
| node NSE | CB | node 221 (x=2, y=2) | 1 | >= 0.9 | ✅ |  |
| node NRMSE | CB | node 431 (x=4, y=2) | 0.00776 | <= 0.1 | ✅ |  |
| node NSE | CB | node 431 (x=4, y=2) | 0.992 | >= 0.9 | ✅ |  |
| node NRMSE | CB | node 746 (x=7, y=2) | 0.00968 | <= 0.1 | ✅ |  |
| node NSE | CB | node 746 (x=7, y=2) | 0.894 | >= 0.9 | ❌ |  |
| field NRMSE | A+ | snapshots t > 0 | 0.00404 | <= 0.0507 | ✅ |  |
| field NRMSE (with t = 0, info) | A+ | all snapshots | 0.0111 |  | info |  |
| field NRMSE | B- | snapshots t > 0 | 0.00406 | <= 0.0508 | ✅ |  |
| field NRMSE (with t = 0, info) | B- | all snapshots | 0.0111 |  | info |  |
| field NRMSE | C+ | snapshots t > 0 | 0.00534 | <= 0.0506 | ✅ |  |
| field NRMSE (with t = 0, info) | C+ | all snapshots | 0.0117 |  | info |  |
| field NRMSE | AB | snapshots t > 0, without the 21 inflow nodes | 0.00592 | <= 0.1 | ✅ |  |
| field NRMSE (all nodes, info) | AB | snapshots t > 0 | 0.0103 |  | info |  |
| field NRMSE (with t = 0, info) | AB | all snapshots, without inflow nodes | 0.00587 |  | info |  |
| field NRMSE | CB | snapshots t > 0, without the 21 inflow nodes | 0.0144 | <= 0.1 | ✅ |  |
| field NRMSE (all nodes, info) | CB | snapshots t > 0 | 0.0173 |  | info |  |
| field NRMSE (with t = 0, info) | CB | all snapshots, without inflow nodes | 0.0143 |  | info |  |
| ∫ΔM relative error | AB | t = 300 d, x ≥ x_1 (without inflow nodes) | 0.00857 | <= 0.1 | ✅ | ∫ΔM CORE2D 1.666, PINN 1.68 |
| ∫ΔM relative error (all nodes, info) | AB | t = 300 d | 0.00956 |  | info | ∫ΔM CORE2D 1.676, PINN 1.692 |
| ΔM sign agreement | AB | 54869 significant points | 1 | >= 1 | ✅ |  |
| ∫ΔM relative error | CB | t = 300 d, x ≥ x_1 (without inflow nodes) | 0.0658 | <= 0.1 | ✅ | ∫ΔM CORE2D 1.203, PINN 1.282 |
| ∫ΔM relative error (all nodes, info) | CB | t = 300 d | 0.0682 |  | info | ∫ΔM CORE2D 1.221, PINN 1.304 |
| ΔM sign agreement | CB | 38551 significant points | 1 | >= 1 | ✅ |  |
| PINN RMSE / kinetic signal | A+ | snapshots t > 0 | 0.0557 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.0218, PINN RMSE 0.00121 |
| PINN RMSE / kinetic signal (with t = 0, info) | A+ | all snapshots | 0.154 |  | info | signal 0.0216, PINN RMSE 0.00332 |
| PINN RMSE / kinetic signal | B- | snapshots t > 0 | 0.0561 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.0217, PINN RMSE 0.00122 |
| PINN RMSE / kinetic signal (with t = 0, info) | B- | all snapshots | 0.155 |  | info | signal 0.0215, PINN RMSE 0.00332 |
| PINN RMSE / kinetic signal | C+ | snapshots t > 0 | 0.182 | <= 0.333 | ✅ | signal = RMSE(kinetic - equilibrium) = 0.000877, PINN RMSE 0.00016 |
| PINN RMSE / kinetic signal (with t = 0, info) | C+ | all snapshots | 0.403 |  | info | signal 0.00087, PINN RMSE 0.000351 |

## Models scored

| case | checkpoint |
|---|---|
| K1-1D-Da0.1 | mineralreaction_kin\models_K1_k1e-3_causal_then_plain_120k\model_final.pt |
| K1-1D-Da1 | mineralreaction_kin\models_K1_k1e-2_causal_then_plain_120k\model_final.pt |
| K1-1D-Da10 | mineralreaction_kin\models_K1_k1e-1_w128f16_causal_then_plain_120k\model_final.pt |
| K2-1D | mineralreaction_kin\models_K2_k1e-3_causal_then_plain_120k\model_final.pt |
| K3-1D | mineralreaction_kin\models_K3_k1e-3_causal_then_plain_120k\model_final.pt |
| K1-2D-Da0.1 | 2Dcases\kin\Case1\models_K1_k1e-3_ebtie_causal_then_plain_120k\phase2_model.pth |
| K1-2D-Da1 | 2Dcases\kin\Case1\models_K1_k1e-2_ebtie_causal_then_plain_120k\phase2_model.pth |
| K1-2D-Da10 | 2Dcases\kin\Case1\models_K1_k1e-1_ebtie_causal_then_plain_120k\phase2_model.pth |
| K2-2D | 2Dcases\kin\Case2\models_K2_k1e-3_ebtie_causal_then_plain_120k\phase2_model.pth |
| K3-2D | 2Dcases\kin\Case3\models_K3_k1e-3_ebtie_causal_then_plain_120k\phase2_model.pth |
