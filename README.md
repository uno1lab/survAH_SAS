# survAH for SAS

## 1. Overview

survAH for SAS is a SAS implementation of the R package
[survAH](https://www.uno1lab.com/survAH/), version 1.3.0, developed by
authors of the R package.

- **Version:** 1.0.0 (2026-12-23)
- **Based on:** R package survAH 1.3.0 (2026-12-11)
- **R package website:** <https://www.uno1lab.com/survAH/>

The survAH package performs two-sample comparisons based on average hazard
with survival weight (AHSW) or general censoring-free incidence rate (CFIR).
The SAS version also fits regression models for average hazard with log or
identity links.

## 2. Developers

- Hajime Uno (author), email: <huno@ds.dfci.harvard.edu>
- Miki Horiguchi (author, maintainer)
- Zihan Qian (author)
- Angela C. Tramontano (contributor)

## 3. Getting started

### 3.1 Download

Clone or download this repository. Keep the `sas/`, `data/`, and
`examples/` folders side by side in the same parent folder. The macros
find each other and the sample data by these paths under `HOME_PATH`:

    survAH_SAS/
      README.md
      LICENSE
      sas/
      data/
      examples/

Requires Base SAS and SAS/IML. SAS/STAT (PROC PHREG) is also required
when `cens_covs=` is used in `%ahreg`.

### 3.2 Set `HOME_PATH`

Set `HOME_PATH` to the full path of the repository folder.

On Windows, for example:

```sas
%let HOME_PATH=C:/projects/survAH_SAS;
```

On Linux or macOS, for example:

```sas
%let HOME_PATH=/home/user/survAH_SAS;
```

### 3.3 Include the main file

**Include `sas/survah.sas` once before calling any macro:**

```sas
%include "&HOME_PATH/sas/survah.sas";
```

This makes the following macros available:

- `%ah1`: Average Hazard (one sample)
- `%ah2`: Two-Sample Comparison of Average Hazard, unstratified or stratified,
  over [0, tau] or a time window [eta, tau]
- `%ahreg`: Regression Analysis with Average Hazard
- `%survah_sample_data`: Load a bundled sample data set (`cm214_pfs`, `myeloid`, or `pbc`)
- `%print_ah2`: Print results of `%ah2`
- `%print_ahreg`: Print results of `%ahreg`

If you specify `out=`, use distinct names for `%ah1`, `%ah2`, and `%ahreg`.

## 4. Run the example

`examples/start_here.sas` runs `%ah2` and `%ahreg` on the bundled sample
data. Set `HOME_PATH` at the top of the file, then run it in either way.

### 4.1 Interactive SAS

Open `examples/start_here.sas` and submit the program.

### 4.2 Batch

From the repository folder:

```sh
sas examples/start_here.sas -log examples/ -print examples/
```

## 5. References

- Uno H, Horiguchi M. [Ratio and difference of average hazard with survival weight](https://doi.org/10.1002/sim.9651). *Statistics in Medicine*. 2023.
- Uno H, Tian L, Horiguchi M, Hattori S, Kehl KL. [Regression models for average hazard](https://doi.org/10.1093/biomtc/ujae037). *Biometrics*. 2024.
- Horiguchi M, Tian L, Kehl KL, Uno H. [Assessing delayed treatment benefits of immunotherapy using long-term average hazard](https://doi.org/10.1007/s10985-025-09671-0). *Lifetime Data Analysis*. 2025.
- Qian Z, Tian L, Horiguchi M, Uno H. [A Novel Stratified Analysis Method for Testing and Estimating Overall Treatment Effects on Time-To-Event Outcomes Using Average Hazard With Survival Weight](https://doi.org/10.1002/sim.70056). *Statistics in Medicine*. 2025.

## 6. License and attribution

### 6.1 License

This is a modified SAS port of the R package [survAH](https://www.uno1lab.com/survAH/),
by Hajime Uno, Miki Horiguchi, and Zihan Qian. This SAS code was translated
and modified from the R code of survAH 1.3.0.
This port is distributed under GNU GPL version 3, with permission from the
authors of the R package survAH; see [LICENSE](LICENSE).

### 6.2 Example data

This repository includes three example data sets in `data/`.
`pbc.csv` uses the 312 randomized patients in the PBC data, and `myeloid.csv` uses the
myeloid data, from the R [survival package](https://cran.r-project.org/package=survival)
(LGPL, version 2 or later). The PBC data are described in a book
(Therneau and Grambsch, Modeling Survival Data, Springer 2000). The myeloid data are simulated from a
trial (Le-Rademacher et al., Clin Trials 2018;15(5):489-498).

`cm214_pfs.csv` contains progression-free survival data that the survAH
authors reconstructed from the published Kaplan-Meier curves of the
CheckMate 214 trial (Motzer et al., N Engl J Med 2018;378(14):1277-1290),
using the method of Guyot et al. (BMC Med Res Methodol 2012;12:9).
