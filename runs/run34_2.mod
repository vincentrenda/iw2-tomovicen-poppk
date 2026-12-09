;; 1. Based on: run31_2
;; 2. Description: Run 34_2 - Run 31_2 + additive IIV on the change at day 100 (between-patient variability of the response)
$PROBLEM Run 34_2 - Run 31_2 + additive IIV on the change at day 100 (between-patient variability of the response)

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

  ; Linear exposure-response on the active metabolite, centred on 38 ug/L (run31_2)
  ; New in run34_2: additive (normal) IIV on the change, which can be negative (course 5.1 slide 22).
  ; In run31_2 the day-100 CWRES were more spread than the baseline CWRES: the between-patient
  ; variability of the response was carried by the single residual error.
  ; With one day-100 record per patient, ETA(2) and the day-100 part of the residual error are
  ; separated only because the baseline record informs SIGMA.
  CHG38 = THETA(2)
  SLOPE = THETA(3)
  CHG   = CHG38 + SLOPE * (CAVGM - 38) + ETA(2)

  IPRED = BASE
  IF (TIME.GT.0) IPRED = BASE * (1 + CHG)   ; fractional change from baseline at day 100
  W     = IPRED * SQRT(SIGMA(1,1))          ; SD of the error (for IWRES only)
  IF (W.LE.0.0001) W = 0.0001
  Y     = IPRED + IPRED * EPS(1)            ; proportional error
  IRES  = DV - IPRED
  IWRES = IRES / W

; Initial estimates: final estimates of run31_2, new OMEGA from the spread of the observed change
$THETA
(0, 44.9)           ; 1 BASE, typical baseline tumour size (mm), run31_2
(-1, -0.142, 2)     ; 2 CHG38, fractional change at day 100 for a metabolite Cavg of 38 ug/L, run31_2
(-0.1, -0.004, 0.1) ; 3 SLOPE, fractional change per ug/L of metabolite Cavg, run31_2

$OMEGA
 0.0035      ; ETA(1) IIV BASE, run31_2
 0.003       ; ETA(2) IIV CHG, additive (SD about 0.055 = 5.5 percentage points), new

$SIGMA
 0.0033      ; proportional error, tumour size, run31_2

$ESTIMATION METHOD=1 INTERACTION MAXEVAL=9999 SIGDIGITS=3 PRINT=5 NOABORT
$COVARIANCE PRINT=E

; DV, PRED, RES and WRES are appended automatically by NONMEM at the end of sdtab
$TABLE ID TIME MDV CAVGM CAVGP CYP IPRED CWRES IWRES
ONEHEADER NOPRINT FILE=sdtab34_2
$TABLE ID BASE CHG ETA1 ETA2
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=patab34_2
