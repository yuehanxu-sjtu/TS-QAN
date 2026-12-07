# TS-QAN

MATLAB code for network reconstruction and secret key rate (SKR) evaluation of a 304-user thermal-state quantum access network (TS-QAN).

The code includes two receiver capabilities (local and global), three security partitions (untrusted, trusted, and all-measured), and four security levels: asymptotic case (AC), finite-size effect (FS), composable security (CS), and finite-size composable security (FC). It evaluates and compares aggregate network SKRs for all 24 combinations.

- `Measured95.csv`: 95 × 4 experimental parameter matrix (modulation variance, excess noise, reconciliation efficiency, and frame error rate), ordered by frequency (19 groups of 5 users).
- `TSQAN.m`: Network reconstruction and security calculations.
- `Run_TSQAN.m`: Parameter settings and calculation entry point.

Run `Run_TSQAN.m` in MATLAB. The `Results/` directory contains reconstructed user parameters (`Users304.csv`), aggregate network SKRs (`Reconstruction.csv`), and individual user SKRs where applicable (`UserRates.csv`). SKRs are in bit/s.
