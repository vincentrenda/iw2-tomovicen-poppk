;; 1. Based on: run02
;; 2. Description: Run 04 - Run 02 + combined error model
$PROBLEM Run 04 - Run 02 + combined error model

; Columns read by position (names can differ from the CSV header)
$INPUT ID TIME AMT ADDL II EVID MDV CMT DV FLAG BLQ LOQ BW AGE ALB CREAT EGFR CYP ETHN

; IGNORE=@        : skip the header line
; FLAG.GT.1       : drop metabolite (2), urine (3), tumour (4) and urine-reset (5) records
; BLQ parent values (< 1 ug/L) are kept: all data method (reported values available)
$DATA ../data/IW2_NONMEM.csv IGNORE=@ IGNORE=(FLAG.GT.1)

$SUBROUTINES ADVAN13 TOL=6

; Compartment numbers must match CMT in the dataset (1 = depot, 2 = parent)

$MODEL
  COMP=(DEPOT, DEFDOSE)     ; 1 gut
  COMP=(CENTRAL, DEFOBS)    ; 2 parent

$PK
  TVCL = THETA(1)
  TVV  = THETA(2)
  TVKA = THETA(3)

  CL = TVCL * EXP(ETA(1))
  V  = TVV  * EXP(ETA(2))
  KA = TVKA

  K  = CL / V               ; elimination rate constant (1/h)

$DES
  DADT(1) = -KA*A(1)
  DADT(2) =  KA*A(1) - K*A(2)

$ERROR
  IPRED = A(2) / V
  ; Combined error: two independent errors -> their VARIANCES add up
  ;   Var(prop) = (IPRED * SD_prop)^2 = IPRED**2 * SIGMA(1,1)
  ;   Var(add)  = SD_add^2            = SIGMA(2,2)
  ;   W = SD_total = SQRT(Var(prop) + Var(add))
  W     = SQRT(IPRED**2 * SIGMA(1,1) + SIGMA(2,2))   ; SD of the error (for IWRES only)
  IF (W.LE.0.0001) W = 0.0001
  IRES  = DV - IPRED
  IWRES = IRES / W                     ; standardised (SD ~ 1)
  Y     = IPRED + IPRED * EPS(1) + EPS(2)   ; combined error (proportional + additive)

; Initial estimates = final estimates of run02 (same data; keeps the KA > K solution of run02)
$THETA
(0, 3.41) ;1 CL/F (L/h)
(0, 20.2) ;2 V/F (L)
(0, 0.251) ;3 KA (1/h)

$OMEGA
 0.561 ; IIV CL 
 0.28 ; IIV V  
		; omega on ka to implement on a later model

$SIGMA
 0.0105 ; proportional error variance (final estimate of run02, CV ~10%)
 0.04   ; additive error variance (SD ~0.2 ug/L = 20% of the LOQ of 1 ug/L -> SD**2 = 0.04)

$ESTIMATION METHOD=1 INTERACTION MAXEVAL=9999 SIGDIGITS=3 PRINT=5 NOABORT
$COVARIANCE PRINT=E

; DV, PRED, RES and WRES are appended automatically by NONMEM at the end of sdtab
$TABLE ID TIME MDV EVID CMT FLAG IPRED CWRES IWRES NPDE BLQ
ONEHEADER NOPRINT FILE=sdtab04
$TABLE ID CL V KA ETA1 ETA2
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=patab04
$TABLE ID BW AGE ALB CREAT EGFR
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=cotab04
$TABLE ID CYP ETHN
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=catab04

