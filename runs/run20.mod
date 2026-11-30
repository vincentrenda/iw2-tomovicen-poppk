;; 1. Based on: run19
;; 2. Description: Run 20 - Clean-up of run19 (ETAs of CLNR and KA removed, ETAs renumbered), control run
$PROBLEM Run 20 - Clean-up of run19 (control run, OFV must equal run19)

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

  ; IIV structure (clean-up of run19, same model): no IIV on CLNR (run16-17) and KA (run18-19).
  ; ETAs renumbered so that V, CLM and VM are consecutive (needed for a later $OMEGA BLOCK)
  CLNR = TVCLNR               ; no IIV (all variability explained by the CYP2D6 groups, run16-17)
  KA   = TVKA                 ; no IIV (omega -> 0 once IIV on VM was added, run18-19)
  V    = TVV   * EXP(ETA(1))  ; IIV on V
  CLM  = TVCLM * EXP(ETA(2))  ; IIV on CLM: without it, the metabolite-specific between-patient variability would go into the residual error
  VM   = TVVM  * EXP(ETA(3))  ; IIV on VM (run18)
  LGFPE = LOG(TVFPE/(1-TVFPE)) + ETA(4)   ; logit scale: IIV keeps FPE between 0 and 1
  FPE   = EXP(LGFPE)/(1+EXP(LGFPE))       ; back-transformation to a fraction
  CLR  = TVCLR * EXP(ETA(5))  ; IIV on CLR (between-patient variability of renal excretion, eGFR to be tested at the SCM)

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

; Initial estimates: final estimates of run19 (full precision, so that the OFV can be compared)
; (see run13.mod for how the first initial values were derived)
$THETA
(0, 0.0751408)    ; 1 CLNR (L/h), CYP2D6 AS 0.5 to 2: run19
(0, 7.39439)      ; 2 V/F (L): run19
(0, 0.279419)     ; 3 KA (1/h): run19
(0, 0.711623)     ; 4 CLM (L/h): run19
(0, 9.84887)      ; 5 VM (L): run19
(0, 0.63039, 1)   ; 6 FPE: typical value (fraction), run19
(0, 0.968552)     ; 7 CLR (L/h): run19
(0, 1.13736)      ; 8 CLNR (L/h), CYP2D6 AS 3: run19

$OMEGA
 0.0453518   ; ETA(1) IIV V (run19 ETA2)
 0.0225501   ; ETA(2) IIV CLM (run19 ETA4)
 0.0246441   ; ETA(3) IIV VM (run19 ETA7)
 0.656592    ; ETA(4) IIV FPE, on the logit scale, not a CV (run19 ETA5)
 0.0518622   ; ETA(5) IIV CLR (run19 ETA6)

$SIGMA
 0.0103517   ; proportional error, parent (run19)
 0.0103423   ; proportional error, metabolite (run19)
 0.04 FIX    ; proportional error, urine, fixed (CV 20 %, assay + collection error, one urine sample per patient)

; Control run: same model and same estimation settings as run19, started from the run19 estimates.
; The OFV must be the same as run19 (4092.367) and the estimates identical, which checks the ETA renumbering.
$ESTIMATION METHOD=1 INTERACTION MAXEVAL=9999 SIGDIGITS=3 PRINT=5 NOABORT
$COVARIANCE PRINT=E

; DV, PRED, RES and WRES are appended automatically by NONMEM at the end of sdtab
$TABLE ID TIME MDV EVID CMT FLAG IPRED CWRES IWRES NPDE BLQ
ONEHEADER NOPRINT FILE=sdtab20
$TABLE ID CLNR V KA CLM VM FPE CLR ETA1 ETA2 ETA3 ETA4 ETA5
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=patab20
$TABLE ID BW AGE ALB CREAT EGFR
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=cotab20
$TABLE ID CYP ETHN
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=catab20

