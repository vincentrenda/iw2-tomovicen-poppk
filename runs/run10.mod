;; 1. Based on: run09
;; 2. Description: Run 10 - Run 09 + IIV on KA (same model as run08, but with ADVAN7)
$PROBLEM Run 10 - Run 09 + IIV on KA (run08 with ADVAN7)

; Columns read by position (names can differ from the CSV header)
$INPUT ID TIME AMT ADDL II EVID MDV CMT DV FLAG BLQ LOQ BW AGE ALB CREAT EGFR CYP ETHN

; IGNORE=@        : skip the header line
; FLAG.GT.1       : drop metabolite (2), urine (3), tumour (4) and urine-reset (5) records
; BLQ parent values (< 1 ug/L) are kept: all data method (reported values available)
$DATA ../data/IW2_NONMEM.csv IGNORE=@ IGNORE=(FLAG.GT.1)

; ADVAN7 = general linear model with real eigenvalues (no $DES, no TOL needed):
; the system is solved from the rate constants Kij (drug moves from compartment i to j)
$SUBROUTINES ADVAN7

; Compartment numbers must match CMT in the dataset (1 = depot, 2 = parent)
; The output compartment (number 0 in the Kij names) is added automatically by NONMEM
$MODEL
  COMP=(DEPOT, DEFDOSE)     ; 1 gut
  COMP=(CENTRAL, DEFOBS)    ; 2 parent

$PK
  TVCL = THETA(1)
  TVV  = THETA(2)
  TVKA = THETA(3)

  CL = TVCL * EXP(ETA(1))
  V  = TVV  * EXP(ETA(2))
  KA = TVKA * EXP(ETA(3))   ; IIV on KA (new in this run)

  K12 = KA                  ; depot (1) -> central (2), absorption (1/h): inherits ETA(3) through KA
  K20 = CL / V              ; central (2) -> output (0), elimination (1/h)

; Same model as the ADVAN13 version (run08), written as ODEs:
;   DADT(1) = -K12*A(1)
;   DADT(2) =  K12*A(1) - K20*A(2)

$ERROR
  IPRED = A(2) / V
  W     = IPRED * SQRT(SIGMA(1,1))   ; SD of the error (for IWRES only)
  IF (W.LE.0.0001) W = 0.0001
  IRES  = DV - IPRED
  IWRES = IRES / W                   ; standardised (SD ~ 1)
  Y     = IPRED + IPRED * EPS(1)     ; proportional error

; Same initial estimates as run08 (final estimates of run02 + omega KA for a CV of 30 %),
; so that run08 (ADVAN13) and run10 (ADVAN7) solve exactly the same problem
$THETA
(0, 3.41) ;1 CL/F (L/h)
(0, 20.2) ;2 V/F (L)
(0, 0.251) ;3 KA (1/h)

$OMEGA
 0.561 ; IIV CL
 0.28  ; IIV V
 0.086 ; IIV KA (CV 30%)

$SIGMA
 0.0105 ; proportional error

$ESTIMATION METHOD=1 INTERACTION MAXEVAL=9999 SIGDIGITS=3 PRINT=5 NOABORT
$COVARIANCE PRINT=E

; DV, PRED, RES and WRES are appended automatically by NONMEM at the end of sdtab
$TABLE ID TIME MDV EVID CMT FLAG IPRED CWRES IWRES NPDE BLQ
ONEHEADER NOPRINT FILE=sdtab10
$TABLE ID CL V KA ETA1 ETA2 ETA3
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=patab10
$TABLE ID BW AGE ALB CREAT EGFR
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=cotab10
$TABLE ID CYP ETHN
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=catab10
