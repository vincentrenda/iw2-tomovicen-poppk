;; 1. Based on: run02
;; 2. Description: Run 07 - Run 02 + peripheral compartment (2-cmt disposition, Q and V3)
$PROBLEM Run 07 - Run 02 + peripheral compartment (2-cmt disposition, Q and V3)

; Columns read by position (names can differ from the CSV header)
$INPUT ID TIME AMT ADDL II EVID MDV CMT DV FLAG BLQ LOQ BW AGE ALB CREAT EGFR CYP ETHN

; IGNORE=@        : skip the header line
; FLAG.GT.1       : drop metabolite (2), urine (3), tumour (4) and urine-reset (5) records
; BLQ parent values (< 1 ug/L) are kept: all data method (reported values available)
$DATA ../data/IW2_NONMEM.csv IGNORE=@ IGNORE=(FLAG.GT.1)

$SUBROUTINES ADVAN13 TOL=6

; This run is an exception since the compartments numbers don't match the CMT numbers in the dataset ( 3 should be metabolite )
; It's acceptable since  we IGNORE=(FLAG.GT.1) and this is a verification run, we think the model does not need a second compartment. If this compartment is needed, we will change the CMT or use FLAG instead of CMT in the $ERROR part

$MODEL
  COMP=(DEPOT, DEFDOSE)     ; 1 gut
  COMP=(CENTRAL, DEFOBS)    ; 2 parent
  COMP=(PERIPH)             ; 3 peripheral

$PK
  TVCL = THETA(1)
  TVV2  = THETA(2) ; V2 = V from run02
  TVKA = THETA(3)
  TVQ  = THETA(4)
  TVV3 = THETA(5)

  CL = TVCL * EXP(ETA(1))
  V2  = TVV2 * EXP(ETA(2))
  KA = TVKA
  Q  = TVQ
  V3 = TVV3

  K  = CL / V2               ; elimination rate constant (1/h)
  K23 = Q / V2              ; central -> peripheral (1/h)
  K32 = Q / V3              ; peripheral -> central (1/h)

$DES
  DADT(1) = -KA*A(1)
  DADT(2) =  KA*A(1) - K*A(2) - K23*A(2) + K32*A(3)
  DADT(3) =  K23*A(2) - K32*A(3)

$ERROR
  IPRED = A(2) / V2
  W     = IPRED * SQRT(SIGMA(1,1))   ; SD of the error (for IWRES only)
  IF (W.LE.0.0001) W = 0.0001
  IRES  = DV - IPRED
  IWRES = IRES / W                   ; standardised (SD ~ 1)
  Y     = IPRED + IPRED * EPS(1)     ; proportional error

; THETA/OMEGA/SIGMA initial estimates from iteration 50 of the first run07 attempt (stopped after 2h20 without convergence)
$THETA
(0, 3.37)  ;1 CL/F (L/h)
(0, 17.6)    ;2 V2/F (L)
(0, 0.245) ;3 KA (1/h)
(0, 4.70)  ;4 Q/F (L/h)
(0, 1.99)   ;5 V3/F (L) 

$OMEGA
 0.563 ; IIV CL 
 0.344 ; IIV V2  
		; omega on ka to implement on a later model

$SIGMA
 0.0106 ; proportional error 

$ESTIMATION METHOD=1 INTERACTION MAXEVAL=9999 SIGDIGITS=3 PRINT=5 NOABORT
$COVARIANCE PRINT=E

; DV, PRED, RES and WRES are appended automatically by NONMEM at the end of sdtab
$TABLE ID TIME MDV EVID CMT FLAG IPRED CWRES IWRES NPDE BLQ
ONEHEADER NOPRINT FILE=sdtab07
$TABLE ID CL V2 KA Q V3 ETA1 ETA2
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=patab07
$TABLE ID BW AGE ALB CREAT EGFR
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=cotab07
$TABLE ID CYP ETHN
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=catab07

