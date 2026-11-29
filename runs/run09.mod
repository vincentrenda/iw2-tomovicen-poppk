;; 1. Based on: run02
;; 2. Description: Run 09 - Run 02 rewritten with ADVAN7 (general linear model), control run: same model, dOFV ~ 0 expected
$PROBLEM Run 09 - Run 02 rewritten with ADVAN7 (control run, same model), control run: same model, dOFV ~ 0 expected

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
  KA = TVKA

  K12 = KA                  ; depot (1) -> central (2), absorption (1/h)
  K20 = CL / V              ; central (2) -> output (0), elimination (1/h)

; Same model as the ADVAN13 version (run02), written as ODEs:
;   DADT(1) = -K12*A(1)
;   DADT(2) =  K12*A(1) - K20*A(2)

$ERROR
  IPRED = A(2) / V
  W     = IPRED * SQRT(SIGMA(1,1))   ; SD of the error (for IWRES only)
  IF (W.LE.0.0001) W = 0.0001
  IRES  = DV - IPRED
  IWRES = IRES / W                   ; standardised (SD ~ 1)
  Y     = IPRED + IPRED * EPS(1)     ; proportional error

; Same initial estimates as run02 (final estimates of run01), so that both runs solve exactly the same problem
$THETA
(0, 3.34) ;1 CL/F (L/h)
(0, 15.1) ;2 V/F (L)
(0, 0.184) ;3 KA (1/h)

$OMEGA
 0.517 ; IIV CL
 0.293 ; IIV V

$SIGMA
 0.0111 ; proportional error

$ESTIMATION METHOD=1 INTERACTION MAXEVAL=9999 SIGDIGITS=3 PRINT=5 NOABORT
$COVARIANCE PRINT=E

; DV, PRED, RES and WRES are appended automatically by NONMEM at the end of sdtab
$TABLE ID TIME MDV EVID CMT FLAG IPRED CWRES IWRES NPDE BLQ
ONEHEADER NOPRINT FILE=sdtab09
$TABLE ID CL V KA ETA1 ETA2
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=patab09
$TABLE ID BW AGE ALB CREAT EGFR
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=cotab09
$TABLE ID CYP ETHN
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=catab09

