;; 1. Based on: 30
;; 2. Description: Bootstrap on Run 30 - Run 28 with covariance step (final model candidate, CLNR one THETA per CYP2D6 AS)
$PROBLEM    Run 30 - Run 28 with covariance step (final model
;           candidate,CLNR one THETA per CYP2D6 AS)
; Columns read by position (names can differ from the CSV header)
$INPUT      ID TIME AMT ADDL II EVID MDV CMT DV FLAG BLQ LOQ BW AGE
            ALB CREAT EGFR CYP ETHN
; IGNORE=@        : skip the header line

; FLAG.EQ.4       : drop tumour (4)

; BLQ parent values (< 1 ug/L) are kept: all data method (reported values available)
$DATA      ..\data\IW2_NONMEM.csv IGNORE=@ IGNORE=(FLAG.EQ.4)

; ADVAN7 = general linear model with real eigenvalues (no $DES, no TOL needed):

; the system is solved from the rate constants Kij (drug moves from compartment i to j)
$SUBROUTINE ADVAN7
; Compartment numbers must match CMT in the dataset (1 = depot, 2 = parent, 3 = metabolite, 4 = urine)

; The output compartment (number 0 in the Kij names) is added automatically by NONMEM
$MODEL      COMP=(DEPOT,DEFDOSE) ; 1 gut
            COMP=(CENTRAL,DEFOBS) ; 2 parent
            COMP=(METABOLITE) ; 3 metabolite
            COMP=(URINE) ; 4 urine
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
  LGFPE = LOG(TVFPE/(1-TVFPE)) + ETA(3)   ; logit scale: IIV keeps FPE between 0 and 1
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

; Initial estimates: final estimates of run28 (from run28.lst)
$THETA  (0,0.0816871) ; 1 CLNR (L/h),CYP2D6 AS 0.5: run28 final
 (0,8.09988) ; 2 V/F (L): run28 final
 (0,0.28688) ; 3 KA (1/h): run28 final
 (0,0.704439) ; 4 CLM (L/h): run28 final
 (0,9.52972) ; 5 VM (L): run28 final
 (0,0.338581,1) ; 6 FPE,CYP2D6 AS 0.5 (fraction): run28 final
 (0,0.991067) ; 7 CLR (L/h): run28 final
 (0,0.932227) ; 8 CLNR (L/h),CYP2D6 AS 3: run28 final
 (0,0.43271,1) ; 9 FPE,CYP2D6 AS 1 (fraction): run28 final
 (0,0.598985,1) ; 10 FPE,CYP2D6 AS 1.5 (fraction): run28 final
 (0,0.686003,1) ; 11 FPE,CYP2D6 AS 2 (fraction): run28 final
 (0,0.860789,1) ; 12 FPE,CYP2D6 AS 3 (fraction): run28 final
 (0,1.2396) ; 13 scale of the shared ETA on VM: run28 final
 (0,0.142606) ; 14 CLNR (L/h),CYP2D6 AS 1: run28 final
 (0,0.124049) ; 15 CLNR (L/h),CYP2D6 AS 1.5: run28 final
 (0,0.365644) ; 16 CLNR (L/h),CYP2D6 AS 2: run28 final
$OMEGA  BLOCK(2)
 0.027265  ; ETA(1) IIV V, also drives VM (run28 final)
 0.026714 0.0289651  ; ETA(2) cov V-CLM and IIV CLM (run28 final)
$OMEGA  0.00509687  ; ETA(3) IIV FPE, logit scale, not a CV (run28 final)
 0.0685929  ; ETA(4) IIV CLR (run28 final)
$SIGMA  0.0101448  ; proportional error, parent (run28 final)
 0.00975216  ; proportional error, metabolite (run28 final)
 0.04  FIX  ; proportional error, urine, fixed (CV 20 %, assay + collection error, one urine sample per patient)
; Final model candidate: covariance step added (RSE, condition number)
$ESTIMATION METHOD=1 INTERACTION MAXEVAL=9999 SIGDIGITS=3 PRINT=5
            NOABORT
; $COVARIANCE PRINT=E
; DV, PRED, RES and WRES are appended automatically by NONMEM at the end of sdtab
; $TABLE      ID TIME MDV EVID CMT FLAG IPRED CWRES IWRES NPDE BLQ
            ; ONEHEADER NOPRINT FILE=sdtab30_boot
; $TABLE      ID CLNR V KA CLM VM FPE TVFPE CLR ETA1 ETA2 ETA3 ETA4
            ; ONEHEADER NOPRINT FIRSTONLY NOAPPEND FILE=patab30_boot
; $TABLE      ID BW AGE ALB CREAT EGFR ONEHEADER NOPRINT FIRSTONLY
            ; NOAPPEND FILE=cotab30_boot
; $TABLE      ID CYP ETHN ONEHEADER NOPRINT FIRSTONLY NOAPPEND
            ; FILE=catab30_boot

