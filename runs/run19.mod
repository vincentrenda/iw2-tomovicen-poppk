;; 1. Based on: run18
;; 2. Description: Run 19 - Run 18 without IIV on KA
$PROBLEM Run 19 - Run 18 without IIV on KA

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
  KA   = TVKA * EXP(ETA(3))   ; no IIV on KA (omega fixed to 0, see $OMEGA), ETA(3) = 0 for all patients
  CLM  = TVCLM * EXP(ETA(4))  ; IIV on CLM: without it, the metabolite-specific between-patient variability would go into the residual error
  VM   = TVVM * EXP(ETA(7))   ; IIV on VM (added in run18, ETA(7) because ETA(1) to ETA(6) are already used)
  LGFPE = LOG(TVFPE/(1-TVFPE)) + ETA(5)   ; logit scale: IIV keeps FPE between 0 and 1
  FPE   = EXP(LGFPE)/(1+EXP(LGFPE))       ; back-transformation to a fraction
  CLR  = TVCLR * EXP(ETA(6))  ; IIV on CLR (between-patient variability of renal excretion, eGFR to be tested at the SCM)

  K12 = KA*(1-FPE)          ; depot (1) -> central (2), absorption (1/h)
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

; Initial estimates: final estimates of run18
; (see run13.mod for how the first initial values were derived)
$THETA
(0, 0.0756)    ; 1 CLNR (L/h), CYP2D6 AS 0.5 to 2: run18
(0, 7.40)      ; 2 V/F (L): run18
(0, 0.279)     ; 3 KA (1/h): run18
(0, 0.712)     ; 4 CLM (L/h): run18
(0, 9.85)      ; 5 VM (L): run18
(0, 0.630, 1)  ; 6 FPE: typical value (fraction), run18
(0, 0.969)     ; 7 CLR (L/h): run18
(0, 1.14)      ; 8 CLNR (L/h), CYP2D6 AS 3: run18

$OMEGA
 0 FIX    ; IIV CLNR removed (omega -> 0 in run16 once the CYP2D6 groups were included), fixed to 0 to keep the ETA numbering
 0.045    ; IIV V (run18)
 0 FIX    ; IIV KA removed (run18: omega 0.0007, RSE 829 %, shrinkage 86 %), fixed to 0 to keep the ETA numbering
 0.0225   ; IIV CLM (run18)
 0.657    ; IIV FPE, on the logit scale, not a CV (run18)
 0.0519   ; IIV CLR (run18)
 0.0244   ; IIV VM (run18)

$SIGMA
 0.0103   ; proportional error, parent (run18)
 0.0103   ; proportional error, metabolite (run18)
 0.04 FIX ; proportional error, urine, fixed (CV 20 %, assay + collection error, one urine sample per patient)

$ESTIMATION METHOD=1 INTERACTION MAXEVAL=9999 SIGDIGITS=3 PRINT=5 NOABORT
$COVARIANCE PRINT=E

; DV, PRED, RES and WRES are appended automatically by NONMEM at the end of sdtab
$TABLE ID TIME MDV EVID CMT FLAG IPRED CWRES IWRES NPDE BLQ
ONEHEADER NOPRINT FILE=sdtab19
$TABLE ID CLNR V KA CLM VM FPE CLR ETA1 ETA2 ETA3 ETA4 ETA5 ETA6 ETA7
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=patab19
$TABLE ID BW AGE ALB CREAT EGFR
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=cotab19
$TABLE ID CYP ETHN
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=catab19

