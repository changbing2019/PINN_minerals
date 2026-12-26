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
| E1-2D | 20 | 12 | **FAIL** |

## E1-2D

| check | quantity | where | value | threshold | result | note |
|---|---|---|---|---|---|---|
| node NRMSE | A+ | node 211 (x=2, y=0) | 0.0399 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 211 (x=2, y=0) | 0.442 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 211 (x=2, y=0) | 0.375 | <= 0.1 | ❌ | t50 CORE2D 9.3 d, PINN 5.8 d |
| node NRMSE | A+ | node 421 (x=4, y=0) | 0.0363 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 421 (x=4, y=0) | 0.826 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 421 (x=4, y=0) | 0.422 | <= 0.1 | ❌ | t50 CORE2D 18.3 d, PINN 10.6 d |
| node NRMSE | A+ | node 741 (x=7, y=1) | 0.034 | <= 0.05 | ✅ |  |
| node NSE | A+ | node 741 (x=7, y=1) | 0.917 | >= 0.95 | ❌ |  |
| t50 relative error | A+ | node 741 (x=7, y=1) | 0.291 | <= 0.1 | ❌ | t50 CORE2D 35.7 d, PINN 25.3 d |
| node NRMSE | B- | node 211 (x=2, y=0) | 0.0244 | <= 0.05 | ✅ |  |
| node NSE | B- | node 211 (x=2, y=0) | 0.286 | >= 0.95 | ❌ |  |
| t50 relative error | B- | node 211 (x=2, y=0) | 0.419 | <= 0.1 | ❌ | t50 CORE2D 11.1 d, PINN 6.5 d |
| node NRMSE | B- | node 421 (x=4, y=0) | 0.0244 | <= 0.05 | ✅ |  |
| node NSE | B- | node 421 (x=4, y=0) | 0.767 | >= 0.95 | ❌ |  |
| t50 relative error | B- | node 421 (x=4, y=0) | 0.447 | <= 0.1 | ❌ | t50 CORE2D 22.8 d, PINN 12.6 d |
| node NRMSE | B- | node 741 (x=7, y=1) | 0.0236 | <= 0.05 | ✅ |  |
| node NSE | B- | node 741 (x=7, y=1) | 0.881 | >= 0.95 | ❌ |  |
| t50 relative error | B- | node 741 (x=7, y=1) | 0.316 | <= 0.1 | ❌ | t50 CORE2D 42.1 d, PINN 28.8 d |
| field NRMSE | A+ | all snapshots | 0.0374 | <= 0.05 | ✅ |  |
| field NRMSE | B- | all snapshots | 0.03 | <= 0.05 | ✅ |  |
