;; 1. Based on: run21
;; 2. Description: Run 22 - Run 21 with one shared ETA for CLM and VM (CLM-VM correlation 0.95 in run21)
$PROBLEM Run 22 - Run 21 with one shared ETA for CLM and VM (CLM-VM correlation 0.95 in run21)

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

  ; IIV structure: no IIV on CLNR (run16-17) and KA (run18-19).
  ; CLM and VM share one ETA (run22): in run21 their ETAs were almost perfectly correlated (r 0.95),
  ; so the ratio CLM/VM (metabolite elimination rate constant K30) hardly varied between patients.
  ; CLM and VM are apparent parameters (divided by the unknown fraction of parent converted to
  ; the metabolite), so a between-patient difference in this fraction changes both in the same proportion.
  ; ETAs renumbered: 1 V, 2 CLM and VM, 3 FPE, 4 CLR
  CLNR = TVCLNR               ; no IIV (all variability explained by the CYP2D6 groups, run16-17)
  KA   = TVKA                 ; no IIV (omega -> 0 once IIV on VM was added, run18-19)
  V    = TVV   * EXP(ETA(1))  ; IIV on V
  CLM  = TVCLM * EXP(ETA(2))  ; IIV on CLM, ETA shared with VM (run22)
  VM   = TVVM  * EXP(ETA(2))  ; same ETA as CLM: K30 = CLM/VM has no IIV (run22)
  LGFPE = LOG(TVFPE/(1-TVFPE)) + ETA(3)   ; logit scale: IIV keeps FPE between 0 and 1
  FPE   = EXP(LGFPE)/(1+EXP(LGFPE))       ; back-transformation to a fraction
  CLR  = TVCLR * EXP(ETA(4))  ; IIV on CLR (between-patient variability of renal excretion, eGFR to be tested at the SCM)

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

; Initial estimates: final estimates of run21
; (see run13.mod for how the first initial values were derived)
$THETA
(0, 0.0695666)    ; 1 CLNR (L/h), CYP2D6 AS 0.5 to 2: run21
(0, 7.26693)      ; 2 V/F (L): run21
(0, 0.280752)     ; 3 KA (1/h): run21
(0, 0.715708)     ; 4 CLM (L/h): run21
(0, 9.94223)      ; 5 VM (L): run21
(0, 0.638191, 1)  ; 6 FPE: typical value (fraction), run21
(0, 0.970067)     ; 7 CLR (L/h): run21
(0, 0.934816)     ; 8 CLNR (L/h), CYP2D6 AS 3: run21

; IIV of V and of the shared CLM-VM ETA correlated (run21: r V-CLM 0.74, r V-VM 0.82)
; Initial values of the shared ETA = means of the run21 values:
; omega2 = (0.0380 + 0.0514)/2 = 0.0447 and cov with V = (0.0227 + 0.0294)/2 = 0.0261
$OMEGA BLOCK(2)
 0.0250317           ; ETA(1) IIV V (run21)
 0.0261 0.0447       ; ETA(2) cov V-(CLM and VM), IIV CLM and VM shared (means of run21)

$OMEGA
 0.647287    ; ETA(3) IIV FPE, on the logit scale, not a CV (run21)
 0.0554413   ; ETA(4) IIV CLR (run21)

$SIGMA
 0.0102551   ; proportional error, parent (run21)
 0.0100445   ; proportional error, metabolite (run21)
 0.04 FIX    ; proportional error, urine, fixed (CV 20 %, assay + collection error, one urine sample per patient)

$ESTIMATION METHOD=1 INTERACTION MAXEVAL=9999 SIGDIGITS=3 PRINT=5 NOABORT
$COVARIANCE PRINT=E

; DV, PRED, RES and WRES are appended automatically by NONMEM at the end of sdtab
$TABLE ID TIME MDV EVID CMT FLAG IPRED CWRES IWRES NPDE BLQ
ONEHEADER NOPRINT FILE=sdtab22
$TABLE ID CLNR V KA CLM VM FPE CLR ETA1 ETA2 ETA3 ETA4
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=patab22
$TABLE ID BW AGE ALB CREAT EGFR
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=cotab22
$TABLE ID CYP ETHN
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=catab22

