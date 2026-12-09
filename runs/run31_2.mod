;; 1. Based on: run30_2
;; 2. Description: Run 31_2 - Run 30_2 + linear effect of the metabolite Cavg on the change at day 100
$PROBLEM Run 31_2 - Run 30_2 + linear effect of the metabolite Cavg on the change at day 100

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

  ; Linear exposure-response on the active metabolite, centred on 38 ug/L (about the median Cavg)
  ; CHG38 = change at Cavg 38 ug/L, SLOPE = additional fractional change per ug/L
  CHG38 = THETA(2)
  SLOPE = THETA(3)
  CHG   = CHG38 + SLOPE * (CAVGM - 38)

  IPRED = BASE
  IF (TIME.GT.0) IPRED = BASE * (1 + CHG)   ; fractional change from baseline at day 100
  W     = IPRED * SQRT(SIGMA(1,1))          ; SD of the error (for IWRES only)
  IF (W.LE.0.0001) W = 0.0001
  Y     = IPRED + IPRED * EPS(1)            ; proportional error
  IRES  = DV - IPRED
  IWRES = IRES / W

; Initial estimates: BASE from observed data, CHG38 and SLOPE from the observed change by CYP2D6 group
; (-6.6 % at Cavg about 24 ug/L, -18.8 % at about 42 ug/L, run21 Cavg values)
$THETA
(0, 45)             ; 1 BASE, typical baseline tumour size (mm)
(-1, -0.14, 2)      ; 2 CHG38, fractional change at day 100 for a metabolite Cavg of 38 ug/L
(-0.1, -0.006, 0.1) ; 3 SLOPE, fractional change per ug/L of metabolite Cavg

$OMEGA
 0.004       ; ETA(1) IIV BASE (CV about 6 %, SD/median of observed baseline)

$SIGMA
 0.002       ; proportional error, tumour size

$ESTIMATION METHOD=1 INTERACTION MAXEVAL=9999 SIGDIGITS=3 PRINT=5 NOABORT
$COVARIANCE PRINT=E

; DV, PRED, RES and WRES are appended automatically by NONMEM at the end of sdtab
$TABLE ID TIME MDV CAVGM CAVGP CYP IPRED CWRES IWRES
ONEHEADER NOPRINT FILE=sdtab31_2
$TABLE ID BASE CHG ETA1
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=patab31_2
