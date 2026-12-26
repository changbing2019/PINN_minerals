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
| K1-1D-Da0.1 | 31 | 28 | **FAIL** |

## K1-1D-Da0.1

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| node NRMSE | A+ | node 21 (x=2) | 0.0639 | <= 0.05 | ❌ |  |
| node NSE | A+ | node 21 (x=2) | 0.852 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 21 (x=2) | 0.48 | <= 0.1 | ❌ | t50 CORE2D 13.1 d, PINN 6.8 d |
| node NRMSE | A+ | node 42 (x=4) | 0.119 | <= 0.05 | ❌ |  |
| node NSE | A+ | node 42 (x=4) | 0.724 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 42 (x=4) | 0.6 | <= 0.1 | ❌ | t50 CORE2D 30.8 d, PINN 12.3 d |
| node NRMSE | A+ | node 71 (x=7) | 0.278 | <= 0.05 | ❌ |  |
| node NSE | A+ | node 71 (x=7) | -0.0854 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 71 (x=7) | 0.724 | <= 0.1 | ❌ | t50 CORE2D 58.8 d, PINN 16.2 d |
| node NRMSE | B- | node 21 (x=2) | 0.147 | <= 0.05 | ❌ |  |
| node NSE | B- | node 21 (x=2) | 0.0573 | >= 0.95 | ❌ |  |
| t50 relative error | B- | node 21 (x=2) | 0.387 | <= 0.1 | ❌ | t50 CORE2D 12.5 d, PINN 7.6 d |
| node NRMSE | B- | node 42 (x=4) | 0.292 | <= 0.05 | ❌ |  |
| node NSE | B- | node 42 (x=4) | -1.33 | >= 0.95 | ❌ |  |
| t50 relative error | B- | node 42 (x=4) | 0.534 | <= 0.1 | ❌ | t50 CORE2D 29.1 d, PINN 13.6 d |
| node NRMSE | B- | node 71 (x=7) | 0.536 | <= 0.05 | ❌ |  |
| node NSE | B- | node 71 (x=7) | -6.44 | >= 0.95 | ❌ |  |
| t50 relative error | B- | node 71 (x=7) | 0.672 | <= 0.1 | ❌ | t50 CORE2D 54.8 d, PINN 18.0 d |
| node NRMSE | AB | node 21 (x=2) | 0.0321 | <= 0.1 | ✅ |  |
| node NSE | AB | node 21 (x=2) | 0.985 | >= 0.9 | ✅ |  |
| node NRMSE | AB | node 42 (x=4) | 0.108 | <= 0.1 | ❌ |  |
| node NSE | AB | node 42 (x=4) | 0.792 | >= 0.9 | ❌ |  |
| node NRMSE | AB | node 71 (x=7) | 0.23 | <= 0.1 | ❌ |  |
| node NSE | AB | node 71 (x=7) | -0.423 | >= 0.9 | ❌ |  |
| field NRMSE | A+ | all snapshots | 0.227 | <= 0.05 | ❌ |  |
| field NRMSE | B- | all snapshots | 0.433 | <= 0.05 | ❌ |  |
| field NRMSE | AB | all snapshots | 0.199 | <= 0.1 | ❌ |  |
| ∫ΔM relative error | AB | t = 300 d | 0.358 | <= 0.1 | ❌ | ∫ΔM CORE2D -1.473, PINN -2 |
| ΔM sign agreement | AB | 2462 significant points | 1 | >= 1 | ✅ |  |
| PINN RMSE / kinetic signal | A+ | all snapshots | 0.49 | <= 0.333 | ❌ | signal = RMSE(kinetic - equilibrium) = 0.0929, PINN RMSE 0.0455 |
| PINN RMSE / kinetic signal | B- | all snapshots | 0.467 | <= 0.333 | ❌ | signal = RMSE(kinetic - equilibrium) = 0.0929, PINN RMSE 0.0433 |

## Models scored

| case | checkpoint / status |
|---|---|
| K1-1D-Da0.1 | mineralreaction_kin\models_K1_k1e-3_5k\model_final.pt |
