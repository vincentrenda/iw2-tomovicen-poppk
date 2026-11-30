;; 1. Based on: run17
;; 2. Description: Run 18 - Run 17 + IIV on VM
$PROBLEM Run 18 - Run 17 + IIV on VM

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
  ; CYP2D6 effect on CLNR added before the SCM (mechanism-based): in run15, the systemic
  ; non-renal clearance was ~0 in AS 0.5 to 2 and high only in AS 3, which a log-normal IIV
  ; cannot describe (estimation failed). Categorical covariate, one THETA per group (course, module 3.1)
  TVCLNR = THETA(1)                    ; non-renal clearance, CYP2D6 AS 0.5 to 2 (reference)
  IF (CYP.EQ.5) TVCLNR = THETA(8)      ; non-renal clearance, CYP2D6 AS 3 (CYP = 5 in the dataset)
  TVV    = THETA(2)
  TVKA   = THETA(3)
  TVCLM  = THETA(4) ; clearance of metabolite
  TVVM   = THETA(5) ; volume of metabolite
  TVFPE  = THETA(6) ; first-pass effect, fraction of the absorbed dose converted to the metabolite during first pass (presystemic)
  TVCLR  = THETA(7) ; renal clearance of the parent

  CLNR = TVCLNR * EXP(ETA(1)) ; no IIV on CLNR (omega fixed to 0, see $OMEGA), ETA(1) = 0 for all patients
  V    = TVV  * EXP(ETA(2))
  KA   = TVKA * EXP(ETA(3))   ; IIV on KA
  CLM  = TVCLM * EXP(ETA(4))  ; IIV on CLM: without it, the metabolite-specific between-patient variability would go into the residual error
  VM   = TVVM * EXP(ETA(7))   ; IIV on VM (added in run18, ETA(7) because ETA(1) to ETA(6) are already used)
  LGFPE = LOG(TVFPE/(1-TVFPE)) + ETA(5)   ; logit scale: IIV keeps FPE between 0 and 1
  FPE   = EXP(LGFPE)/(1+EXP(LGFPE))       ; back-transformation to a fraction
  CLR  = TVCLR * EXP(ETA(6))  ; IIV on CLR (between-patient variability of renal excretion, eGFR to be tested at the SCM)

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

; Initial estimates: final estimates of run17
; (see run13.mod for how the first initial values were derived)
$THETA
(0, 0.0697)    ; 1 CLNR (L/h), CYP2D6 AS 0.5 to 2: run17
(0, 7.31)      ; 2 V/F (L): run17
(0, 0.272)     ; 3 KA (1/h): run17
(0, 0.707)     ; 4 CLM (L/h): run17
(0, 9.66)      ; 5 VM (L): run17
(0, 0.629, 1)  ; 6 FPE: typical value (fraction), run17
(0, 0.979)     ; 7 CLR (L/h): run17
(0, 1.12)      ; 8 CLNR (L/h), CYP2D6 AS 3: run17

$OMEGA
 0 FIX    ; IIV CLNR removed (omega -> 0 in run16 once the CYP2D6 groups were included), fixed to 0 to keep the ETA numbering
 0.0421   ; IIV V (run17)
 0.0176   ; IIV KA (run17)
 0.0165   ; IIV CLM (run17)
 0.651    ; IIV FPE, on the logit scale, not a CV (run17)
 0.0569   ; IIV CLR (run17)
 0.1      ; IIV VM (new, CV about 30 %, as for CLM in run11)

$SIGMA
 0.0104   ; proportional error, parent (run17)
 0.0116   ; proportional error, metabolite (run17)
 0.04 FIX ; proportional error, urine, fixed (CV 20 %, assay + collection error, one urine sample per patient)
$ESTIMATION METHOD=1 INTERACTION MAXEVAL=9999 SIGDIGITS=3 PRINT=5 NOABORT
$COVARIANCE PRINT=E

; DV, PRED, RES and WRES are appended automatically by NONMEM at the end of sdtab
$TABLE ID TIME MDV EVID CMT FLAG IPRED CWRES IWRES NPDE BLQ
ONEHEADER NOPRINT FILE=sdtab18
$TABLE ID CLNR V KA CLM VM FPE CLR ETA1 ETA2 ETA3 ETA4 ETA5 ETA6 ETA7
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=patab18
$TABLE ID BW AGE ALB CREAT EGFR
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=cotab18
$TABLE ID CYP ETHN
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=catab18

