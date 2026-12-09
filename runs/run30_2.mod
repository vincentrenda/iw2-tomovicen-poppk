;; 1. Based on: run30
;; 2. Description: Run 30_2 - Exposure-response null model: baseline with IIV and a common change at day 100, no exposure effect
$PROBLEM Run 30_2 - Exposure-response null model: baseline with IIV and a common change at day 100, no exposure effect

$INPUT ID TIME DV MDV CAVGM CAVGP CYP ETHN BW AGE EGFR

; IGNORE=@ : skip the header line
; Dataset made by scripts/exposure_response/er_data_prep.R: two tumour size records per patient
; (TIME 0 = baseline, TIME 2400 = after 100 daily doses), CAVGM and CAVGP = individual
; steady-state Cavg (ug/L) of the metabolite and of the parent from run30 (IPP approach, course 6.1)
$DATA ../data/IW2_ER_run30.csv IGNORE=@

$PRED
  ; Baseline estimated with IIV (approach B1, course 5.3 slide 11), raw tumour size in mm (course 5.1 slide 15)
  TVBASE = THETA(1)
  BASE   = TVBASE * EXP(ETA(1))

  ; No exposure effect: one change common to all patients (disease progression, placebo
  ; and drug effect at 1 mg cannot be separated, no placebo arm, course 5.3 slide 23)
  CHG = THETA(2)

  IPRED = BASE
  IF (TIME.GT.0) IPRED = BASE * (1 + CHG)   ; fractional change from baseline at day 100
  W     = IPRED * SQRT(SIGMA(1,1))          ; SD of the error (for IWRES only)
  IF (W.LE.0.0001) W = 0.0001
  Y     = IPRED + IPRED * EPS(1)            ; proportional error
  IRES  = DV - IPRED
  IWRES = IRES / W

; Initial estimates: observed data (median baseline 44.7 mm, median change -13.5 %)
$THETA
(0, 45)             ; 1 BASE, typical baseline tumour size (mm)
(-1, -0.14, 2)      ; 2 CHG, fractional change from baseline at day 100

$OMEGA
 0.004       ; ETA(1) IIV BASE (CV about 6 %, SD/median of observed baseline)

$SIGMA
 0.002       ; proportional error, tumour size

$ESTIMATION METHOD=1 INTERACTION MAXEVAL=9999 SIGDIGITS=3 PRINT=5 NOABORT
$COVARIANCE PRINT=E

; DV, PRED, RES and WRES are appended automatically by NONMEM at the end of sdtab
$TABLE ID TIME MDV CAVGM CAVGP CYP IPRED CWRES IWRES
ONEHEADER NOPRINT FILE=sdtab30_2
$TABLE ID BASE CHG ETA1
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=patab30_2
