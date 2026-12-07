;; 1. Based on: run21
;; 2. Description: Run 24 - Run 21 + CYP2D6 on FPE, one THETA per activity score category
$PROBLEM Run 24 - Run 21 + CYP2D6 on FPE, one THETA per activity score category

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
  TVCLR  = THETA(7) ; renal clearance of the parent

  ; CYP2D6 effect on FPE added before the SCM (run24, mechanism-based): CYP2D6 converts the prodrug
  ; into the active metabolite. In run21, ETA(FPE) vs CYP: Spearman 0.98, median individual FPE
  ; 0.38, 0.48, 0.63, 0.73, 0.88 from AS 0.5 to AS 3 (regular increase, so the 5 categories are kept).
  ; Same coding as CYP2D6 on CLNR: one THETA per category (course, module 3.1, slides 31-33).
  ; Each THETA is bounded between 0 and 1, so the logit below is always defined
  ; (the default PsN scm coding, TVFPE x effect, could give TVFPE > 1).
  TVFPE  = THETA(6)                    ; first-pass effect, CYP2D6 AS 0.5 (CYP = 1, reference)
  IF (CYP.EQ.2) TVFPE = THETA(9)       ; first-pass effect, CYP2D6 AS 1 (CYP = 2)
  IF (CYP.EQ.3) TVFPE = THETA(10)      ; first-pass effect, CYP2D6 AS 1.5 (CYP = 3)
  IF (CYP.EQ.4) TVFPE = THETA(11)      ; first-pass effect, CYP2D6 AS 2 (CYP = 4)
  IF (CYP.EQ.5) TVFPE = THETA(12)      ; first-pass effect, CYP2D6 AS 3 (CYP = 5)

  ; IIV structure (clean-up of run19, same model): no IIV on CLNR (run16-17) and KA (run18-19).
  ; ETAs renumbered in run20 so that V, CLM and VM are consecutive: their ETAs are correlated in the $OMEGA BLOCK(3) (run21)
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

; Initial estimates: final estimates of run21 (from run21.lst, last iteration)
; New THETAs 6 and 9 to 12 (FPE per AS category): median individual FPE of run21 per CYP group
$THETA
(0, 0.069567)     ; 1 CLNR (L/h), CYP2D6 AS 0.5 to 2: run21
(0, 7.2669)       ; 2 V/F (L): run21
(0, 0.28075)      ; 3 KA (1/h): run21
(0, 0.71571)      ; 4 CLM (L/h): run21
(0, 9.9422)       ; 5 VM (L): run21
(0, 0.38, 1)      ; 6 FPE, CYP2D6 AS 0.5 (fraction): median individual FPE in run21
(0, 0.97007)      ; 7 CLR (L/h): run21
(0, 0.93482)      ; 8 CLNR (L/h), CYP2D6 AS 3: run21
(0, 0.48, 1)      ; 9 FPE, CYP2D6 AS 1 (fraction): median individual FPE in run21
(0, 0.63, 1)      ; 10 FPE, CYP2D6 AS 1.5 (fraction): median individual FPE in run21
(0, 0.73, 1)      ; 11 FPE, CYP2D6 AS 2 (fraction): median individual FPE in run21
(0, 0.88, 1)      ; 12 FPE, CYP2D6 AS 3 (fraction): median individual FPE in run21

; IIV of V, CLM and VM correlated (run21). Lower triangle, row by row
$OMEGA BLOCK(3)
 0.025032                     ; ETA(1) IIV V (run21)
 0.022745 0.038044            ; ETA(2) cov V-CLM and IIV CLM (run21)
 0.029392 0.042112 0.051421   ; ETA(3) cov V-VM, cov CLM-VM and IIV VM (run21)

$OMEGA
 0.64729     ; ETA(4) IIV FPE, logit scale, not a CV (run21, expected to decrease with CYP2D6)
 0.055441    ; ETA(5) IIV CLR (run21)

$SIGMA
 0.010255    ; proportional error, parent (run21)
 0.010045    ; proportional error, metabolite (run21)
 0.04 FIX    ; proportional error, urine, fixed (CV 20 %, assay + collection error, one urine sample per patient)

$ESTIMATION METHOD=1 INTERACTION MAXEVAL=9999 SIGDIGITS=3 PRINT=5 NOABORT
$COVARIANCE PRINT=E

; DV, PRED, RES and WRES are appended automatically by NONMEM at the end of sdtab
$TABLE ID TIME MDV EVID CMT FLAG IPRED CWRES IWRES NPDE BLQ
ONEHEADER NOPRINT FILE=sdtab24
$TABLE ID CLNR V KA CLM VM FPE TVFPE CLR ETA1 ETA2 ETA3 ETA4 ETA5
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=patab24
$TABLE ID BW AGE ALB CREAT EGFR
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=cotab24
$TABLE ID CYP ETHN
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=catab24
