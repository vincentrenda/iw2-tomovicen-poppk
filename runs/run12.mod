;; 1. Based on: run11
;; 2. Description: Run 12 - Run 11 + first-pass conversion
$PROBLEM Run 12 - Run 11 + first-pass conversion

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
  TVFPE = THETA(6)  ; first-pass effect,  fraction of the absorbed dose converted to the metabolite during first pass (presystemic)

  CL = TVCL * EXP(ETA(1))
  V  = TVV  * EXP(ETA(2))
  KA = TVKA * EXP(ETA(3))   ; IIV on KA
  CLM = TVCLM * EXP(ETA(4)) ; IIV on CLM: without it, the metabolite-specific between-patient variability would go into the residual error
  VM = TVVM
  FPE = TVFPE 

  K12 = KA*(1-FPE)          ; depot (1) -> central (2), absorption (1/h): inherits ETA(3) through KA
  K13 = FPE*KA              ; depot (1) -> metabolite (3) 
  K23 = CL / V              ; central (2) -> metabolite (3), considering that all parent transform into metabolite (hypothesis: fm = 1), for elimination, see run with urine data
  K30 = CLM / VM            ; metabolite (3) -> elimination 


;   DADT(1) = -K12*A(1) - K13*A(1)
;   DADT(2) =  K12*A(1) - K23*A(2)
;   DADT(3) =  K23*A(2) - K30*A(3) + K13*A(1)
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

;final estimates of run11 (not KA -> run10 and VM)
$THETA
(0, 3.4) ;1 CL/F (L/h)
(0, 22.4) ;2 V/F (L)
(0, 0.244) ;3 KA (1/h)
(0, 1.11) ;4 CLM (L/h)
(0, 30) ;5 VM (L): max/min of the metabolite over one dosing interval ~ 2.7 = e^(k x 24 h) -> k = ln(2.7)/24 = 0.041 1/h -> VM = CLM/k = 30 L
(0, 0.5, 1) ; 6 FPE fraction so between 0 and 1, initial value -> unknown fraction so starting from the middle of the interval 

$OMEGA
 0.561 ; IIV CL
 0.274 ; IIV V
 0.0254 ; IIV KA 
 0.102 ; IIV CLM (CV ~33 %)

$SIGMA
 0.0103 ; proportional error
 0.0578 ; proportional error on metabolite

$ESTIMATION METHOD=1 INTERACTION MAXEVAL=9999 SIGDIGITS=3 PRINT=5 NOABORT
$COVARIANCE PRINT=E

; DV, PRED, RES and WRES are appended automatically by NONMEM at the end of sdtab
$TABLE ID TIME MDV EVID CMT FLAG IPRED CWRES IWRES NPDE BLQ
ONEHEADER NOPRINT FILE=sdtab12
$TABLE ID CL V KA CLM VM FPE ETA1 ETA2 ETA3 ETA4
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=patab12
$TABLE ID BW AGE ALB CREAT EGFR
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=cotab12
$TABLE ID CYP ETHN
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=catab12

