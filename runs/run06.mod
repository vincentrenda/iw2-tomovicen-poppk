;; 1. Based on: run02
;; 2. Description: Run 06 - Run 02 + lag time
$PROBLEM Run 06 - Run 02 + lag time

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
  TVALAG1 = THETA(4)

  CL = TVCL * EXP(ETA(1))
  V  = TVV  * EXP(ETA(2))
  KA = TVKA
  ALAG1 = TVALAG1

  K  = CL / V               ; elimination rate constant (1/h)

$DES
  DADT(1) = -KA*A(1)
  DADT(2) =  KA*A(1) - K*A(2)

$ERROR
  IPRED = A(2) / V
  W     = IPRED * SQRT(SIGMA(1,1))   ; SD of the error (for IWRES only)
  IF (W.LE.0.0001) W = 0.0001
  IRES  = DV - IPRED
  IWRES = IRES / W                   ; standardised (SD ~ 1)
  Y     = IPRED + IPRED * EPS(1)     ; proportional error

; Initial estimates: THETA(1-3), OMEGA and SIGMA = final estimates of run02; ALAG1 = new parameter
$THETA
(0, 3.41) ;1 CL/F (L/h)
(0, 20.2) ;2 V/F (L)
(0, 0.251) ;3 KA (1/h)
(0, 0.4, 2)  ;4 ALAG1 (h), initial ~0.4 h: concentrations rise from ~0.4-0.6 h after the dose in some patients

$OMEGA
 0.561 ; IIV CL 
 0.28 ; IIV V  
		; omega on ka to implement on a later model

$SIGMA
 0.0105 ; proportional error 

$ESTIMATION METHOD=1 INTERACTION MAXEVAL=9999 SIGDIGITS=3 PRINT=5 NOABORT
$COVARIANCE PRINT=E

; DV, PRED, RES and WRES are appended automatically by NONMEM at the end of sdtab
$TABLE ID TIME MDV EVID CMT FLAG IPRED CWRES IWRES NPDE BLQ
ONEHEADER NOPRINT FILE=sdtab06
$TABLE ID CL V KA ALAG1 ETA1 ETA2
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=patab06
$TABLE ID BW AGE ALB CREAT EGFR
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=cotab06
$TABLE ID CYP ETHN
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=catab06

