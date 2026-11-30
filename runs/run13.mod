;; 1. Based on: run12
;; 2. Description: Run 13 - Run 12 + urine
$PROBLEM Run 13 - Run 12 + urine

; Columns read by position (names can differ from the CSV header)
$INPUT ID TIME AMT ADDL II EVID MDV CMT DV FLAG BLQ LOQ BW AGE ALB CREAT EGFR CYP ETHN

; IGNORE=@        : skip the header line
; FLAG.EQ.4       : drop tumour (4)
; BLQ parent values (< 1 ug/L) are kept: all data method (reported values available)
$DATA ../data/IW2_NONMEM.csv IGNORE=@ IGNORE=(FLAG.EQ.4)

; ADVAN7 = general linear model with real eigenvalues (no $DES, no TOL needed):
; the system is solved from the rate constants Kij (drug moves from compartment i to j)
$SUBROUTINES ADVAN7

; Compartment numbers must match CMT in the dataset (1 = depot, 2 = parent, 3 = metabolite, 4 = urine)
; The output compartment (number 0 in the Kij names) is added automatically by NONMEM
$MODEL
  COMP=(DEPOT, DEFDOSE)     ; 1 gut
  COMP=(CENTRAL, DEFOBS)    ; 2 parent
  COMP=(METABOLITE)         ; 3 metabolite
  COMP=(URINE)              ; 4 urine

$PK
  TVCLNR = THETA(1) ; non-renal clearance of the parent
  TVV    = THETA(2)
  TVKA   = THETA(3)
  TVCLM  = THETA(4) ; clearance of metabolite
  TVVM   = THETA(5) ; volume of metabolite
  TVFPE  = THETA(6) ; first-pass effect, fraction of the absorbed dose converted to the metabolite during first pass (presystemic)
  TVCLR  = THETA(7) ; renal clearance of the parent

  CLNR = TVCLNR * EXP(ETA(1)) ; IIV on CLNR (CYP2D6-related variability, see run12 ETA1); IIV on CLR to be tested later
  V    = TVV  * EXP(ETA(2))
  KA   = TVKA * EXP(ETA(3))   ; IIV on KA
  CLM  = TVCLM * EXP(ETA(4))  ; IIV on CLM: without it, the metabolite-specific between-patient variability would go into the residual error
  VM   = TVVM
  FPE  = TVFPE
  CLR  = TVCLR

  K12 = KA*(1-FPE)          ; depot (1) -> central (2), absorption (1/h): inherits ETA(3) through KA
  K13 = FPE*KA              ; depot (1) -> metabolite (3)
  K23 = CLNR / V            ; central (2) -> metabolite (3): assumes all non-renal clearance forms the measured metabolite (fm = 1 for CLNR, not identifiable), so CLM and VM are apparent
  K24 = CLR / V             ; central (2) -> renal elimination (4)
  K30 = CLM / VM            ; metabolite (3) -> elimination

;   DADT(1) = -K12*A(1) - K13*A(1)
;   DADT(2) =  K12*A(1) - K23*A(2) - K24*A(2)
;   DADT(3) =  K23*A(2) - K30*A(3) + K13*A(1)
;   DADT(4) =  K24*A(2)
$ERROR
  IF (CMT.EQ.2) THEN                       ; parent
    IPRED = A(2) / V
    W     = IPRED * SQRT(SIGMA(1,1))       ; SD of the error (for IWRES only)
    Y     = IPRED + IPRED * EPS(1)         ; proportional error
  ENDIF

  IF (CMT.EQ.3) THEN                       ; metabolite
    IPRED = A(3) / VM
    W     = IPRED * SQRT(SIGMA(2,2))       ; SD of the error (for IWRES only)
    Y     = IPRED + IPRED * EPS(2)         ; proportional error
  ENDIF

  IF (CMT.EQ.4) THEN                       ; urine (cumulative amount, ug)
    IPRED = A(4)
    W     = IPRED * SQRT(SIGMA(3,3))       ; SD of the error (for IWRES only)
    Y     = IPRED + IPRED * EPS(3)         ; proportional error
  ENDIF
  ; NM-TRAN does not allow EPS in a nested IF (ELSE IF), hence three separate IF blocks

  IF (W.LE.0.0001) W = 0.0001
  IRES  = DV - IPRED
  IWRES = IRES / W                         ; standardised (SD ~ 1)

; Initial estimates: run12 apparent values, rescaled for FPE = 0.3
; run12: CL/(1-FPE) ~ 3.4 L/h and V/(1-FPE) ~ 16 L describe the parent profile
; CLR ~ 1.15 L/h: amount of parent in urine / parent AUC over the same period (median of the patients, from the data)
; FPE cannot exceed ~0.66: above that, too little parent reaches the blood to explain the urine amounts. Start at 0.3
$THETA
(0, 1.2)      ; 1 CLNR (L/h): total CL = (1-0.3)*3.4 = 2.4 L/h, minus CLR 1.15
(0, 11)       ; 2 V/F (L): (1-0.3)*16 = 11 L
(0, 0.198)    ; 3 KA (1/h): run12
(0, 0.8)      ; 4 CLM (L/h): metabolite formed ~ Dose - Ae = 1000 - 340 = 660 ug per 24 h -> 27.5 ug/h / 34 ug/L
(0, 9)        ; 5 VM (L): run12 metabolite half-life ~8 h -> k = 0.087 1/h -> VM = 0.8/0.087
(0, 0.3, 1)   ; 6 FPE: fraction, must stay below 0.66 for CLNR >= 0
(0, 1.15)     ; 7 CLR (L/h): from urine and parent AUC (data)

$OMEGA
 0.565  ; IIV CLNR (run12 IIV CL)
 0.526  ; IIV V (run12)
 0.120  ; IIV KA (run12)
 0.077  ; IIV CLM (run12)

$SIGMA
 0.0108 ; proportional error, parent (run12)
 0.0131 ; proportional error, metabolite (run12)
 0.04   ; proportional error, urine (CV ~20 %, collection + assay)

$ESTIMATION METHOD=1 INTERACTION MAXEVAL=9999 SIGDIGITS=3 PRINT=5 NOABORT
$COVARIANCE PRINT=E

; DV, PRED, RES and WRES are appended automatically by NONMEM at the end of sdtab
$TABLE ID TIME MDV EVID CMT FLAG IPRED CWRES IWRES NPDE BLQ
ONEHEADER NOPRINT FILE=sdtab13
$TABLE ID CLNR V KA CLM VM FPE CLR ETA1 ETA2 ETA3 ETA4
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=patab13
$TABLE ID BW AGE ALB CREAT EGFR
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=cotab13
$TABLE ID CYP ETHN
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=catab13

