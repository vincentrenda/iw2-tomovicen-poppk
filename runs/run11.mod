;; 1. Based on: run10
;; 2. Description: Run 11 - Run 10 + metabolite
$PROBLEM Run 11 - Run 10 + metabolite

; Columns read by position (names can differ from the CSV header)
$INPUT ID TIME AMT ADDL II EVID MDV CMT DV FLAG BLQ LOQ BW AGE ALB CREAT EGFR CYP ETHN

; IGNORE=@        : skip the header line
; FLAG.GT.2       : drop urine (3), tumour (4) and urine-reset (5) records
; BLQ parent values (< 1 ug/L) are kept: all data method (reported values available)
$DATA ../data/IW2_NONMEM.csv IGNORE=@ IGNORE=(FLAG.GT.2)

; ADVAN7 = general linear model with real eigenvalues (no $DES, no TOL needed):
; the system is solved from the rate constants Kij (drug moves from compartment i to j)
$SUBROUTINES ADVAN7

; Compartment numbers must match CMT in the dataset (1 = depot, 2 = parent, 3 = metabolite)
; The output compartment (number 0 in the Kij names) is added automatically by NONMEM
$MODEL
  COMP=(DEPOT, DEFDOSE)     ; 1 gut
  COMP=(CENTRAL, DEFOBS)    ; 2 parent
  COMP=(METABOLITE)         ; 3 metabolite

$PK
  TVCL = THETA(1)
  TVV  = THETA(2)
  TVKA = THETA(3)
  TVCLM = THETA(4)  ; clearance of metabolite
  TVVM = THETA(5)   ; volume of metabolite

  CL = TVCL * EXP(ETA(1))
  V  = TVV  * EXP(ETA(2))
  KA = TVKA * EXP(ETA(3))   ; IIV on KA
  CLM = TVCLM * EXP(ETA(4)) ; IIV on CLM: without it, the metabolite-specific between-patient variability would go into the residual error
  VM = TVVM

  K12 = KA                  ; depot (1) -> central (2), absorption (1/h): inherits ETA(3) through KA
  K23 = CL / V              ; central (2) -> metabolite (3), considering that all parent transform into metabolite (hypothesis: fm = 1), for elimination, see run with urine data
  K30 = CLM / VM            ; metabolite (3) -> elimination 


;   DADT(1) = -K12*A(1)
;   DADT(2) =  K12*A(1) - K23*A(2)
;   DADT(3) =  K23*A(2) - K30*A(3)
$ERROR
  IF (CMT.EQ.2) THEN                     ; parent
	IPRED = A(2) / V
	W     = IPRED * SQRT(SIGMA(1,1))   ; SD of the error (for IWRES only)
 	Y     = IPRED + IPRED * EPS(1)     ; proportional error

  ELSE 					 ; metabolite
	IPRED = A(3) / VM
	W     = IPRED * SQRT(SIGMA(2,2))   ; SD of the error (for IWRES only)
	Y     = IPRED + IPRED * EPS(2)     ; proportional error  
  ENDIF
  
  IF (W.LE.0.0001) W = 0.0001
  IRES  = DV - IPRED
  IWRES = IRES / W                   ; standardised (SD ~ 1)

;final estimates of run10 + CLM and VM
$THETA
(0, 3.42) ;1 CL/F (L/h)
(0, 19.5) ;2 V/F (L)
(0, 0.244) ;3 KA (1/h)
(0, 1.22) ;4 CLM (L/h): at steady state, formation rate = elimination rate of the metabolite: 1000 ug / 24 h = CLM x 34 ug/L (median metabolite conc.) -> CLM = 1.22 L/h
(0, 30)   ;5 VM (L): max/min of the metabolite over one dosing interval ~ 2.7 = e^(k x 24 h) -> k = ln(2.7)/24 = 0.041 1/h -> VM = CLM/k = 30 L

$OMEGA
 0.568 ; IIV CL
 0.251 ; IIV V
 0.0293 ; IIV KA 
 0.086 ; IIV CLM (initial: CV 30 %, between-patient CV of mean metabolite conc. ~33 %)

$SIGMA
 0.0102 ; proportional error
 0.0102 ; proportional error on metabolite

$ESTIMATION METHOD=1 INTERACTION MAXEVAL=9999 SIGDIGITS=3 PRINT=5 NOABORT
$COVARIANCE PRINT=E

; DV, PRED, RES and WRES are appended automatically by NONMEM at the end of sdtab
$TABLE ID TIME MDV EVID CMT FLAG IPRED CWRES IWRES NPDE BLQ
ONEHEADER NOPRINT FILE=sdtab11
$TABLE ID CL V KA CLM VM ETA1 ETA2 ETA3 ETA4
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=patab11
$TABLE ID BW AGE ALB CREAT EGFR
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=cotab11
$TABLE ID CYP ETHN
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=catab11

