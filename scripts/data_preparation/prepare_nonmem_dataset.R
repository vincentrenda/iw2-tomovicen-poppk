# =====================================================================
# IW2 - Tomovicen : préparation du dataset NONMEM
# Entrée  : IW2_Dataset_clean.csv
# Sortie  : IW2_NONMEM.csv
# =====================================================================

pacman::p_load(dplyr, tidyr)

raw <- read.csv("IW2_Dataset_clean.csv")

# ---------------------------------------------------------------------
# 1. Lignes de dose à TIME = 0
#    DOSES = 100 prises entre 0 et 2400 h (2400 exclu), soit 0, 24, ..., 2376 h
#    -> 1 dose à TIME 0 + ADDL = DOSES - 1 = 99 doses supplémentaires (II = 24)
# ---------------------------------------------------------------------
dose0 <- raw |>
  filter(is.na(OBSID)) |>
  mutate(AMT  = AMOUNT,
         ADDL = DOSES - 1,
         II   = 24,
         EVID = 1, MDV = 1,
         CMT  = 1,          # compartiment dépôt (gut)
         DV   = 0,
         FLAG = 0)          # 0 = dose

# ---------------------------------------------------------------------
# 2. Dose explicite à TIME = 2400
#    Elle a eu lieu (pré-dose à 2400 h puis prélèvements post-dose),
#    mais n'est pas comptée dans DOSES. On l'écrit sur une ligne à part,
#    placée APRÈS les prélèvements pré-dose (voir le tri plus bas).
# ---------------------------------------------------------------------
dose2400 <- dose0 |>
  mutate(TIME = 2400, ADDL = 0, II = 0)

# ---------------------------------------------------------------------
# 3. Remise à zéro du compartiment urinaire à 2400 h
#    (vessie vidée au moment de la prise)
#    CMT = -4 : éteint le compartiment 4 (le vide)
#    CMT =  4 : le rallume, avec une quantité de 0
# ---------------------------------------------------------------------
reset_off <- dose0 |>
  mutate(TIME = 2400, AMT = 0, ADDL = 0, II = 0,
         EVID = 2, MDV = 1, CMT = -4, FLAG = 5)   # 5 = reset urine
reset_on  <- reset_off |> mutate(CMT = 4)

# ---------------------------------------------------------------------
# 4. Observations
#    CMT : 2 = parent, 3 = métabolite, 4 = urine, 5 = tumeur
#    BLQ : 1 si parent < 1 µg/L ou métabolite < 5 µg/L
# ---------------------------------------------------------------------
obs <- raw |>
  filter(!is.na(OBSID)) |>
  mutate(AMT = 0, ADDL = 0, II = 0,
         EVID = 0, MDV = 0,
         CMT  = OBSID + 1,
         DV   = OBS,
         FLAG = OBSID)       # 1 parent, 2 métabolite, 3 urine, 4 tumeur

# ---------------------------------------------------------------------
# 5. Assemblage, tri, covariables
#    ORDER fixe l'ordre des lignes au même TIME :
#    observations (pré-dose) -> reset urine (off puis on) -> dose
# ---------------------------------------------------------------------
nm <- bind_rows(obs, reset_off, reset_on, dose2400, dose0) |>
  mutate(
    BLQ = case_when(FLAG == 1 & DV < 1 ~ 1, # if parent and dv < 1, then BLQ = 1
                    FLAG == 2 & DV < 5 ~ 1, # if metabolite and dv < 5, then BLQ = 1
                    TRUE ~ 0),
    LOQ = case_when(FLAG == 1 ~ 1,  #if parent LOQ = 1
                    FLAG == 2 ~ 5, # if metabolite LOQ = 5 
                    TRUE ~ 0),
    # NONMEM ne lit pas le texte : ethnicity recodée en chiffres
    ETHN = case_when(ethnicity == "White" ~ 1,
                     ethnicity == "Black or African American" ~ 2,
                     ethnicity == "Asian" ~ 3,
                     ethnicity == "Other" ~ 4),
    CYP = CYP_2D6,
    ORDER = case_when(EVID == 0 ~ 1,   # new column created with order inside the same time -> see arrange
                      CMT == -4 ~ 2,
                      CMT == 4 & EVID == 2 ~ 3,
                      EVID == 1 ~ 4)
  ) |>
  arrange(ID, TIME, ORDER) |>   # arrange with ID, within ID with time, Within the same time with ORDER
  select(ID, TIME, AMT, ADDL, II, EVID, MDV, CMT, DV, FLAG, BLQ, LOQ,
         BW, AGE, ALB, CREAT, eGFR, CYP, ETHN)  # ORDER and others like amount, obs, obsid,... are not selected

# Contrôles rapides
stopifnot(!anyNA(nm))
table(nm$FLAG, nm$EVID)

# "." pour NONMEM, pas de guillemets ; en-tête lu avec IGNORE=@
write.csv(nm, "IW2_NONMEM.csv", row.names = FALSE, quote = FALSE, na = ".")
