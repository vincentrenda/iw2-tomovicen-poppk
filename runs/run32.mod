;; 1. Based on: run30
;; 2. Description: Run 32 - Run 30 without IIV on FPE (OMEGA FPE fixed to 0), retest on the final model candidate
$PROBLEM Run 32 - Run 30 without IIV on FPE (OMEGA fixed to 0)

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
  ; run28: CYP2D6 on CLNR with one THETA per activity score (5 categories instead of AS 0.5-2 vs AS 3),
  ; tested manually (the IF coding is not handled by the PsN scm). Question: does CLNR also vary between
  ; AS 0.5 and AS 2? (urine DV/IPRED 1.07, 1.10, 1.06, 1.00 from AS 0.5 to AS 2 in run21)
  TVCLNR = THETA(1)                    ; non-renal clearance, CYP2D6 AS 0.5 (CYP = 1, reference)
  IF (CYP.EQ.2) TVCLNR = THETA(14)     ; non-renal clearance, CYP2D6 AS 1 (CYP = 2)
  IF (CYP.EQ.3) TVCLNR = THETA(15)     ; non-renal clearance, CYP2D6 AS 1.5 (CYP = 3)
  IF (CYP.EQ.4) TVCLNR = THETA(16)     ; non-renal clearance, CYP2D6 AS 2 (CYP = 4)
  IF (CYP.EQ.5) TVCLNR = THETA(8)      ; non-renal clearance, CYP2D6 AS 3 (CYP = 5)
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

  ; IIV structure: no IIV on CLNR (run16-17) and KA (run18-19). IIV on FPE kept in run25 (removal dOFV +4.18).
  ; run26: in run24 and run25 the V-VM correlation reached 0.996 and 0.999 (covariance step blocked:
  ; "parameter estimate is near its boundary"). V and VM therefore share one ETA, scaled by THETA(13)
  ; (ratio of the SD of VM to the SD of V). The OMEGA block is reduced to V-CLM. ETAs renumbered:
  ; ETA(3) is now FPE and ETA(4) is CLR (ETA(4) and ETA(5) in run24).
  ; run32: removal of the IIV on FPE retested on the final model candidate (run30). Since run25, CYP2D6 was also
  ; added on CLNR (run28), and in run30 the FPE variance was small and poorly estimated: OMEGA 0.0051 (SD 0.07
  ; on the logit scale), RSE 67 %, ETA shrinkage 43 %. OMEGA(3,3) is fixed to 0 instead of removing ETA(3), so
  ; the ETA numbering stays the same as in run26-31 (gof.R and etacov2.R unchanged).
  ; Decision: OFV increase vs run30 < 3.84 -> IIV on FPE removed (run32 = final model);
  ;           OFV increase > 3.84 -> IIV kept (run30 = final model).
  CLNR = TVCLNR                        ; no IIV (all variability explained by the CYP2D6 groups, run16-17)
  KA   = TVKA                          ; no IIV (omega -> 0 once IIV on VM was added, run18-19)
  V    = TVV   * EXP(ETA(1))           ; IIV on V
  CLM  = TVCLM * EXP(ETA(2))           ; IIV on CLM: without it, the metabolite-specific between-patient variability would go into the residual error
  VM   = TVVM  * EXP(THETA(13)*ETA(1)) ; IIV on VM through the ETA of V (run26), SD(VM) = THETA(13) x SD(V)
  LGFPE = LOG(TVFPE/(1-TVFPE)) + ETA(3)   ; logit scale: IIV keeps FPE between 0 and 1 (ETA(3) fixed to 0 in run32: FPE = TVFPE)
  FPE   = EXP(LGFPE)/(1+EXP(LGFPE))       ; back-transformation to a fraction
  CLR  = TVCLR * EXP(ETA(4))           ; IIV on CLR (eGFR tested at the SCM, not retained: dOFV -1.19)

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

; Initial estimates: final estimates of run30 (from run30.ext)
$THETA
(0, 0.081687)     ; 1 CLNR (L/h), CYP2D6 AS 0.5: run30 final
(0, 8.0999)       ; 2 V/F (L): run30 final
(0, 0.28688)      ; 3 KA (1/h): run30 final
(0, 0.70444)      ; 4 CLM (L/h): run30 final
(0, 9.5297)       ; 5 VM (L): run30 final
(0, 0.33858, 1)   ; 6 FPE, CYP2D6 AS 0.5 (fraction): run30 final
(0, 0.99107)      ; 7 CLR (L/h): run30 final
(0, 0.93223)      ; 8 CLNR (L/h), CYP2D6 AS 3: run30 final
(0, 0.43271, 1)   ; 9 FPE, CYP2D6 AS 1 (fraction): run30 final
(0, 0.59899, 1)   ; 10 FPE, CYP2D6 AS 1.5 (fraction): run30 final
(0, 0.686, 1)     ; 11 FPE, CYP2D6 AS 2 (fraction): run30 final
(0, 0.86079, 1)   ; 12 FPE, CYP2D6 AS 3 (fraction): run30 final
(0, 1.2396)       ; 13 scale of the shared ETA on VM: run30 final
(0, 0.14261)      ; 14 CLNR (L/h), CYP2D6 AS 1: run30 final
(0, 0.12405)      ; 15 CLNR (L/h), CYP2D6 AS 1.5: run30 final
(0, 0.36564)      ; 16 CLNR (L/h), CYP2D6 AS 2: run30 final

$OMEGA BLOCK(2)
 0.027265                     ; ETA(1) IIV V, also drives VM (run30 final)
 0.026714 0.028965            ; ETA(2) cov V-CLM and IIV CLM (run30 final)

; run32: IIV on FPE removed (fixed to 0). run30: 0.0051, RSE 67 %, ETA shrinkage 43 %
$OMEGA 0 FIX   ; ETA(3) IIV FPE, logit scale (fixed to 0 in run32)
$OMEGA 0.068593  ; ETA(4) IIV CLR (run30 final)

$SIGMA
 0.010145    ; proportional error, parent (run30 final)
 0.0097522   ; proportional error, metabolite (run30 final)
 0.04 FIX    ; proportional error, urine, fixed (CV 20 %, assay + collection error, one urine sample per patient)

; Covariance step kept: if the IIV removal is accepted, run32 is the final model (RSE, condition number)
$ESTIMATION METHOD=1 INTERACTION MAXEVAL=9999 SIGDIGITS=3 PRINT=5 NOABORT
$COVARIANCE PRINT=E

; DV, PRED, RES and WRES are appended automatically by NONMEM at the end of sdtab
$TABLE ID TIME MDV EVID CMT FLAG IPRED CWRES IWRES NPDE BLQ
ONEHEADER NOPRINT FILE=sdtab32
$TABLE ID CLNR V KA CLM VM FPE TVFPE CLR ETA1 ETA2 ETA3 ETA4
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=patab32
$TABLE ID BW AGE ALB CREAT EGFR
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=cotab32
$TABLE ID CYP ETHN
ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=catab32
