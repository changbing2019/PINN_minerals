# 2-D equilibrium PINN acceptance against CORE2D (solutes)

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
| E2-2D | 20 | 11 | **FAIL** |

## E2-2D

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| node NRMSE | A+ | node 211 (x=2, y=0) | 0.00935 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 211 (x=2, y=0) | 0.745 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 211 (x=2, y=0) | 0.0133 | <= 0.1 | ✅ | t50 CORE2D 11.5 d, PINN 11.3 d |
| node NRMSE | A+ | node 421 (x=4, y=0) | 0.018 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 421 (x=4, y=0) | 0.702 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 421 (x=4, y=0) | 0.309 | <= 0.1 | ❌ | t50 CORE2D 23.8 d, PINN 16.4 d |
| node NRMSE | A+ | node 741 (x=7, y=1) | 0.0205 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 741 (x=7, y=1) | 0.789 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 741 (x=7, y=1) | 0.38 | <= 0.1 | ❌ | t50 CORE2D 43.0 d, PINN 26.6 d |
| node NRMSE | B-2 | node 211 (x=2, y=0) | 0.0205 | <= 0.05 | ✅ |  |
| node NSE | B-2 | node 211 (x=2, y=0) | 0.788 | >= 0.95 | ❌ |  |
| t50 relative error | B-2 | node 211 (x=2, y=0) | 0.0865 | <= 0.1 | ✅ | t50 CORE2D 9.8 d, PINN 10.6 d |
| node NRMSE | B-2 | node 421 (x=4, y=0) | 0.035 | <= 0.05 | ✅ |  |
| node NSE | B-2 | node 421 (x=4, y=0) | 0.778 | >= 0.95 | ❌ |  |
| t50 relative error | B-2 | node 421 (x=4, y=0) | 0.22 | <= 0.1 | ❌ | t50 CORE2D 19.5 d, PINN 15.2 d |
| node NRMSE | B-2 | node 741 (x=7, y=1) | 0.0398 | <= 0.05 | ✅ |  |
| node NSE | B-2 | node 741 (x=7, y=1) | 0.845 | >= 0.95 | ❌ |  |
| t50 relative error | B-2 | node 741 (x=7, y=1) | 0.34 | <= 0.1 | ❌ | t50 CORE2D 37.5 d, PINN 24.7 d |
| field NRMSE | A+ | all snapshots | 0.0382 | <= 0.05 | ✅ |  |
| field NRMSE | B-2 | all snapshots | 0.0506 | <= 0.05 | ❌ |  |
