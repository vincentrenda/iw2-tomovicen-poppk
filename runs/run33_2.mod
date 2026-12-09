;; 1. Based on: run31_2
;; 2. Description: Run 33_2 - Run 31_2 with the parent Cavg instead of the metabolite Cavg (comparison of exposure metrics)
$PROBLEM Run 33_2 - Run 31_2 with the parent Cavg instead of the metabolite Cavg (comparison of exposure metrics)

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

  ; Same linear model as run31_2, driven by the parent (prodrug) Cavg, centred on 16 ug/L (about the median)
  ; Same number of parameters as run41: OFV compared directly (course 5.1 slides 10 and 23)
  CHG16 = THETA(2)
  SLOPE = THETA(3)
  CHG   = CHG16 + SLOPE * (CAVGP - 16)

  IPRED = BASE
  IF (TIME.GT.0) IPRED = BASE * (1 + CHG)   ; fractional change from baseline at day 100
  W     = IPRED * SQRT(SIGMA(1,1))          ; SD of the error (for IWRES only)
  IF (W.LE.0.0001) W = 0.0001
  Y     = IPRED + IPRED * EPS(1)            ; proportional error
  IRES  = DV - IPRED
  IWRES = IRES / W

; Initial estimates: BASE from observed data, CHG16 and SLOPE from the observed change by CYP2D6 group
; (parent Cavg falls with AS while the shrinkage increases: positive slope expected)
$THETA
(0, 45)             ; 1 BASE, typical baseline tumour size (mm)
(-1, -0.14, 2)      ; 2 CHG16, fractional change at day 100 for a parent Cavg of 16 ug/L
(-0.1, 0.005, 0.1)  ; 3 SLOPE, fractional change per ug/L of parent Cavg

$OMEGA
 0.004       ; ETA(1) IIV BASE (CV about 6 %, SD/median of observed baseline)

$SIGMA
 0.002       ; proportional error, tumour size

$ESTIMATION METHOD=1 INTERACTION MAXEVAL=9999 SIGDIGITS=3 PRINT=5 NOABORT
$COVARIANCE PRINT=E

; DV, PRED, RES and WRES are appended automatically by NONMEM at the end of sdtab
$TABLE ID TIME MDV CAVGM CAVGP CYP IPRED CWRES IWRES
ONEHEADER NOPRINT FILE=sdtab33_2
$TABLE ID BASE CHG ETA1
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=patab33_2
