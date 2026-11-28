;; 1. Based on: run02
;; 2. Description: Run 05 - Run 02 + flip-flop control: KA constrained below K (KA < K)
$PROBLEM Run 05 - Run 02 + flip-flop control: KA constrained below K (KA < K)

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
  TVK  = TVCL / TVV               ; typical elimination rate constant (1/h)
  TVKA = TVK * THETA(3)           ; typical KA forced below typical K (THETA(3) < 1)

  CL = TVCL * EXP(ETA(1))
  V  = TVV  * EXP(ETA(2))
  KA = TVKA

  K  = CL / V                     ; individual elimination rate constant (1/h)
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

; Initial estimates: CL/F from run02, V/F and KA/K ratio from run01 (KA < K solution)
; OMEGA and SIGMA from run02 (same data, same error model)
$THETA
(0, 3.41) ;1 CL/F (L/h)
(0, 15.1) ;2 V/F (L) run01 value
(0, 0.83, 1)   ; 3 KA/K ratio (typical), upper bound 1 forces KA < K (flip-flop side), 0,83 = initial value (KA/k of run01 = 0,184 / 0,221)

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
ONEHEADER NOPRINT FILE=sdtab05
$TABLE ID CL V KA TVKA TVK ETA1 ETA2
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=patab05
$TABLE ID BW AGE ALB CREAT EGFR
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=cotab05
$TABLE ID CYP ETHN
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=catab05

