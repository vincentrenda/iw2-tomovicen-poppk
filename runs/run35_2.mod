;; 1. Based on: run31_2
;; 2. Description: Run 35_2 - Run 31_2 with a separate proportional residual error at day 100
$PROBLEM Run 35_2 - Run 31_2 with a separate proportional residual error at day 100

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
  CHG38 = THETA(2)
  SLOPE = THETA(3)
  CHG   = CHG38 + SLOPE * (CAVGM - 38)

  IPRED = BASE
  IF (TIME.GT.0) IPRED = BASE * (1 + CHG)   ; fractional change from baseline at day 100

  ; New in run35_2: one residual error per visit. In run31_2 the day-100 CWRES were more spread
  ; than the baseline CWRES. EPS(2) at day 100 holds the measurement error and the unexplained
  ; between-patient variability of the response. An additive IIV on CHG (run34_2) was not
  ; estimable: two ETAs for two records per patient, SIGMA went to 0.
  ; NM-TRAN does not allow EPS in a nested IF (ELSE IF), hence two separate IF blocks
  IF (TIME.EQ.0) THEN                       ; baseline
    W = IPRED * SQRT(SIGMA(1,1))            ; SD of the error (for IWRES only)
    Y = IPRED + IPRED * EPS(1)              ; proportional error, baseline
  ENDIF
  IF (TIME.GT.0) THEN                       ; day 100
    W = IPRED * SQRT(SIGMA(2,2))            ; SD of the error (for IWRES only)
    Y = IPRED + IPRED * EPS(2)              ; proportional error, day 100
  ENDIF
  IF (W.LE.0.0001) W = 0.0001
  IRES  = DV - IPRED
  IWRES = IRES / W

; Initial estimates: final estimates of run31_2, SIGMA split by visit (lower at baseline)
$THETA
(0, 44.9)           ; 1 BASE, typical baseline tumour size (mm), run31_2
(-1, -0.142, 2)     ; 2 CHG38, fractional change at day 100 for a metabolite Cavg of 38 ug/L, run31_2
(-0.1, -0.004, 0.1) ; 3 SLOPE, fractional change per ug/L of metabolite Cavg, run31_2

$OMEGA
 0.0035      ; ETA(1) IIV BASE, run31_2

$SIGMA
 0.0015      ; proportional error, tumour size at baseline (measurement error)
 0.005       ; proportional error, tumour size at day 100 (measurement + unexplained response)

$ESTIMATION METHOD=1 INTERACTION MAXEVAL=9999 SIGDIGITS=3 PRINT=5 NOABORT
$COVARIANCE PRINT=E

; DV, PRED, RES and WRES are appended automatically by NONMEM at the end of sdtab
$TABLE ID TIME MDV CAVGM CAVGP CYP IPRED CWRES IWRES
ONEHEADER NOPRINT FILE=sdtab35_2
$TABLE ID BASE CHG ETA1
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=patab35_2
