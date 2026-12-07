;; 1. Based on: run26
;; 2. Description: Run 27 - Run 26 + ethnicity on FPE (additive shift on the logit scale, White as reference)
$PROBLEM Run 27 - Run 26 + ethnicity on FPE (logit scale, White as reference)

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

  ; CYP2D6 effect on FPE added before the SCM (run24, mechanism-based, dOFV -297 for 4 parameters):
  ; one THETA per activity score category, each bounded between 0 and 1 (same coding as CYP2D6 on CLNR)
  TVFPE  = THETA(6)                    ; first-pass effect, CYP2D6 AS 0.5 (CYP = 1, reference)
  IF (CYP.EQ.2) TVFPE = THETA(9)       ; first-pass effect, CYP2D6 AS 1 (CYP = 2)
  IF (CYP.EQ.3) TVFPE = THETA(10)      ; first-pass effect, CYP2D6 AS 1.5 (CYP = 3)
  IF (CYP.EQ.4) TVFPE = THETA(11)      ; first-pass effect, CYP2D6 AS 2 (CYP = 4)
  IF (CYP.EQ.5) TVFPE = THETA(12)      ; first-pass effect, CYP2D6 AS 3 (CYP = 5)

  ; IIV structure: no IIV on CLNR (run16-17) and KA (run18-19). IIV on FPE kept (run25: removal dOFV +4.18).
  ; run26: in run24 and run25 the V-VM correlation reached 0.996 and 0.999 (covariance step blocked:
  ; "parameter estimate is near its boundary"). V and VM therefore share one ETA, scaled by THETA(13)
  ; (ratio of the SD of VM to the SD of V). The OMEGA block is reduced to V-CLM. ETAs renumbered:
  ; ETA(3) is now FPE and ETA(4) is CLR (ETA(4) and ETA(5) in run24).
  CLNR = TVCLNR                        ; no IIV (all variability explained by the CYP2D6 groups, run16-17)
  KA   = TVKA                          ; no IIV (omega -> 0 once IIV on VM was added, run18-19)
  V    = TVV   * EXP(ETA(1))           ; IIV on V
  CLM  = TVCLM * EXP(ETA(2))           ; IIV on CLM: without it, the metabolite-specific between-patient variability would go into the residual error
  VM   = TVVM  * EXP(THETA(13)*ETA(1)) ; IIV on VM through the ETA of V (run26), SD(VM) = THETA(13) x SD(V)
  ; run27: ethnicity on FPE, tested manually (not in the PsN scm: its multiplicative coding TVFPE x effect
  ; could give FPE > 1). Additive shift on the logit scale, so FPE stays between 0 and 1.
  ; Reference = White (ETHN = 1, n = 22). CYP2D6 is already in the model, so the ethnicity effect is
  ; adjusted for the CYP2D6 imbalance (Asian patients more often AS 0.5-1, 8 of 13).
  ETHFPE = 0                           ; White (ETHN = 1, reference)
  IF (ETHN.EQ.2) ETHFPE = THETA(14)    ; Black or African American (ETHN = 2), shift on the logit of FPE
  IF (ETHN.EQ.3) ETHFPE = THETA(15)    ; Asian (ETHN = 3), shift on the logit of FPE
  IF (ETHN.EQ.4) ETHFPE = THETA(16)    ; Other (ETHN = 4), shift on the logit of FPE
  LGTVFP = LOG(TVFPE/(1-TVFPE)) + ETHFPE  ; typical FPE (CYP2D6 and ethnicity) on the logit scale
  TVFPEE = EXP(LGTVFP)/(1+EXP(LGTVFP))    ; typical FPE (CYP2D6 and ethnicity), for patab27
  LGFPE = LGTVFP + ETA(3)                 ; logit scale: IIV keeps FPE between 0 and 1
  FPE   = EXP(LGFPE)/(1+EXP(LGFPE))       ; back-transformation to a fraction
  CLR  = TVCLR * EXP(ETA(4))           ; IIV on CLR (eGFR to be tested at the SCM)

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

; Initial estimates: final estimates of run26 (from run26.lst, iteration 28)
; New THETAs 14 to 16 (ethnicity shifts): start near 0 (no effect), bounded -5 to 5 on the logit scale
$THETA
(0, 0.062396)     ; 1 CLNR (L/h), CYP2D6 AS 0.5 to 2: run26
(0, 7.1883)       ; 2 V/F (L): run26
(0, 0.28355)      ; 3 KA (1/h): run26
(0, 0.71425)      ; 4 CLM (L/h): run26
(0, 10.025)       ; 5 VM (L): run26
(0, 0.37487, 1)   ; 6 FPE, CYP2D6 AS 0.5, White (fraction): run26
(0, 0.98964)      ; 7 CLR (L/h): run26
(0, 0.69143)      ; 8 CLNR (L/h), CYP2D6 AS 3: run26
(0, 0.48371, 1)   ; 9 FPE, CYP2D6 AS 1, White (fraction): run26
(0, 0.63546, 1)   ; 10 FPE, CYP2D6 AS 1.5, White (fraction): run26
(0, 0.73554, 1)   ; 11 FPE, CYP2D6 AS 2, White (fraction): run26
(0, 0.87775, 1)   ; 12 FPE, CYP2D6 AS 3, White (fraction): run26
(0, 1.2122)       ; 13 scale of the shared ETA on VM: run26
(-5, 0.01, 5)     ; 14 FPE logit shift, Black or African American vs White: new
(-5, 0.01, 5)     ; 15 FPE logit shift, Asian vs White: new
(-5, 0.01, 5)     ; 16 FPE logit shift, Other vs White: new

$OMEGA BLOCK(2)
 0.029010                     ; ETA(1) IIV V, also drives VM (run26)
 0.027398 0.029353            ; ETA(2) cov V-CLM and IIV CLM (run26)

$OMEGA
 0.0032761   ; ETA(3) IIV FPE, logit scale, not a CV (run26)
 0.068858    ; ETA(4) IIV CLR (run26)

$SIGMA
 0.010154    ; proportional error, parent (run26)
 0.0098361   ; proportional error, metabolite (run26)
 0.04 FIX    ; proportional error, urine, fixed (CV 20 %, assay + collection error, one urine sample per patient)

; No $COVARIANCE: covariate test, only the OFV is needed (to be added back if the effect is kept)
$ESTIMATION METHOD=1 INTERACTION MAXEVAL=9999 SIGDIGITS=3 PRINT=5 NOABORT

; DV, PRED, RES and WRES are appended automatically by NONMEM at the end of sdtab
$TABLE ID TIME MDV EVID CMT FLAG IPRED CWRES IWRES NPDE BLQ
ONEHEADER NOPRINT FILE=sdtab27
$TABLE ID CLNR V KA CLM VM FPE TVFPE TVFPEE CLR ETA1 ETA2 ETA3 ETA4
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=patab27
$TABLE ID BW AGE ALB CREAT EGFR
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=cotab27
$TABLE ID CYP ETHN
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=catab27
