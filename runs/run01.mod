;; 1. Based on: -
;; 2. Description: Parent only, 1-cmt, first-order absorption, prop error, BLQ excluded (M1)
$PROBLEM Run 1 - Tomovicen parent only, 1-cmt, first-order absorption, prop error, BLQ excluded (M1)

; Columns read by position (names can differ from the CSV header)
$INPUT ID TIME AMT ADDL II EVID MDV CMT DV FLAG BLQ LOQ BW AGE ALB CREAT EGFR CYP ETHN

; IGNORE=@        : skip the header line
; FLAG.GT.1       : drop metabolite (2), urine (3), tumour (4) and urine-reset (5) records
; BLQ.EQ.1        : drop parent values < LOQ (M1 method)
; Data file is in the data/ folder, one level above runs/
$DATA ../data/IW2_NONMEM.csv IGNORE=@ IGNORE=(FLAG.GT.1,BLQ.EQ.1)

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
  W     = IPRED * SQRT(SIGMA(1,1))   ; SD of the error (for IWRES only)
  IF (W.LE.0.0001) W = 0.0001
  IRES  = DV - IPRED
  IWRES = IRES / W                   ; standardised (SD ~ 1)
  Y     = IPRED + IPRED * EPS(1)     ; proportional error

$THETA
  (0, 3)      ; 1 CL/F (L/h)
  (0, 20)     ; 2 V/F (L)
  (0, 0.4)    ; 3 KA (1/h)

$OMEGA
  0.1           ; IIV CL (~32% CV)
  0.1           ; IIV V  (~32% CV)
		; omega on ka to implement on a later model
$SIGMA
  0.04    	; proportional error (~20% CV)

$ESTIMATION METHOD=1 INTERACTION MAXEVAL=9999 SIGDIGITS=3 PRINT=5 NOABORT
$COVARIANCE PRINT=E

; Standard tables (readable by Pirana / xpose)
; DV, PRED, RES and WRES are appended automatically by NONMEM at the end of sdtab
$TABLE ID TIME MDV EVID CMT FLAG IPRED CWRES IWRES NPDE
       ONEHEADER NOPRINT FILE=sdtab01
$TABLE ID CL V KA ETA1 ETA2
       ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=patab01
$TABLE ID BW AGE ALB CREAT EGFR
       ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=cotab01
$TABLE ID CYP ETHN
       ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=catab01

