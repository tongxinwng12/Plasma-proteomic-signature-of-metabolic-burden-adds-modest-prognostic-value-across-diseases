# ============================================================================
# ALL_IN_ONE_revised.R  —  complete analysis pipeline in a single file
#
# 修订版（基于 ALL_IN_ONE.R），修复以下在 local({}) 结构与 31 GB 内存机器上暴露的问题：
#   1) clusterExport 默认从全局环境取变量 → 新增 cluster_export()，安全地构造导出环境
#   2) 传给 worker 的函数把整个步骤局部环境（含大对象）一起序列化 → 包装 parLapply/parLapplyLB，
#      发送前将函数闭包指向 globalenv（导出对象均已在 worker 全局环境）
#   3) build_riskset 使用完整 171 列宽表 → 7 个步骤导出前裁剪到实际使用的列
#   4) 按步骤限制并行数（全局 16；STEP 09 = 8；bootstrap = 6；STEP 18 = 2），不影响任何统计结果
#   5) GSEA 中同一基因符号重复（NTproBNP→NPPB）导致静默失败 → 按 |t| 去重后运行
#   6) STEP 18 打印在个别终点出错时崩溃 → 改为完整打印
#   7) 路径可移植化：helpers_riskset.R 与 Fig2e 外部输入按 PROJ 定位；STEP 22 使用 PROJ 而非硬编码路径
#   8) 图 2–4 版式与投稿版对齐：Fig2 增加子图 f（亚组 AUROC/R²）；Fig3 轴标签/图例措辞与内嵌比较组图例；
#      Fig4 改为投稿版 layout A（a 三栏森林图 / b 双带散点 / c MBS 构成）；亚组计算步骤前移至绘图步骤之前
#
# Run:
#   "D:/r语言/R-4.5.2/bin/Rscript.exe" --vanilla 03_code/ALL_IN_ONE.R
#
# Order: cohort -> outcomes -> PheWAS -> proteomics -> incremental value ->
#        joint strata -> mechanism -> ranking -> calibration/NRI ->
#        competing risk -> supplement tables -> figures.
# Each step runs inside local({}), so objects do not leak between steps.
# Logs: 03_results/logs/*.log
# Requires the raw UK Biobank extract and 02_data_intermediate (paths in config).
# ============================================================================

# ---------------------------- configuration ----------------------------
# 00_config.R  —— 所有脚本先 source 本文件
# 用法：在项目根目录下运行  Rscript 03_code/01_build_cohort.R
suppressPackageStartupMessages({
  library(data.table); library(survival)
})

ROOT <- normalizePath(Sys.getenv("PROJ_ROOT", unset = "D:/00000000000学习资料/毕业论文/11.16最新版"), winslash = "/")
# 原始输入（只读，不改动）。所有原始数据默认集中在 毕业论文/0数据整理/；
# gp_data 与原始 PMBS 系数表若已移入 0数据整理/ 会自动优先使用，否则回退到旧位置。
RAW <- normalizePath(Sys.getenv("RAW_ROOT", unset = "D:/00000000000学习资料/毕业论文"), winslash = "/")
RAW_IN <- file.path(RAW, "0数据整理")
# 按候选顺序解析输入文件：返回第一个存在的路径；required=TRUE 时全部缺失即中止
resolve_input <- function(..., required = TRUE) {
  cand <- c(...)
  hit <- cand[file.exists(cand)]
  if (length(hit)) return(normalizePath(hit[1], winslash = "/"))
  if (required) stop("找不到原始数据文件，已尝试：\n  ", paste(cand, collapse = "\n  "), call. = FALSE)
  NULL
}
RAW_SUBSET <- resolve_input(file.path(RAW_IN, "ukb.23.9.subset.csv"))
OLINK_FILE <- resolve_input(file.path(RAW_IN, "olink_wider2924.csv.gz"))
ICD_MAP    <- resolve_input(file.path(RAW_IN, "UKB_Phecode_v1.2b1_ICD_Mapping.txt"))
MED_FILE   <- resolve_input(file.path(RAW_IN, "medication_interview.csv"))
# GP 数据（13 个文件）：优先 0数据整理/gp_data，回退 毕业论文/gp_data
GP_DIR     <- resolve_input(file.path(RAW_IN, "gp_data"), file.path(RAW, "gp_data"))
# 原始 PMBS 系数表（仅用于日志中的蛋白重叠核对；缺失不阻断流程）
ORIG_COEF  <- resolve_input(file.path(RAW_IN, "PMBS_final_Ridge_protein_coefficients_r09.csv"),
                            file.path(RAW, "3蛋白数据/PMBS_final_Ridge_protein_coefficients_r09.csv"),
                            required = FALSE)

DATA <- file.path(ROOT, "02_data_intermediate")   # 含个体水平数据，勿对外共享
TAB  <- file.path(ROOT, "03_results/tables")
FIG  <- file.path(ROOT, "03_results/figures")
LOG  <- file.path(ROOT, "03_results/logs")
for (d in c(DATA, TAB, FIG, LOG)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

SEED       <- 20260914
LAG_DAYS   <- 365L
ADMIN_END  <- as.IDate("2022-10-31")
N_CORES    <- 16L

COVARS      <- c("Age", "Sex", "White_race", "Smoking_status", "Alcohol_intake_frequency2",
                 "Education", "Ipaq_activity_group", "Townsend_deprivation_index")
FACTOR_VARS <- c("Sex", "White_race", "Smoking_status", "Alcohol_intake_frequency2",
                 "Education", "Ipaq_activity_group")

normalize_phecode <- function(x) {
  vapply(trimws(as.character(x)), function(z) {
    if (is.na(z) || z == "" || z == "NA") return(NA_character_)
    n <- suppressWarnings(as.numeric(z)); if (is.na(n)) return(z)
    s <- sprintf("%.10f", n); s <- sub("0+$", "", s); s <- sub("[.]$", "", s)
    p <- strsplit(s, "[.]")[[1]]
    if (length(p) == 1) sprintf("%03d", as.integer(p[1])) else paste0(sprintf("%03d", as.integer(p[1])), ".", p[2])
  }, character(1), USE.NAMES = FALSE)
}

log_msg <- function(...) {
  m <- paste0(format(Sys.time(), "%H:%M:%S"), "  ", paste0(..., collapse = ""))
  cat(m, "\n"); cat(m, "\n", file = file.path(LOG, paste0(Sys.getenv("STEP", "run"), ".log")), append = TRUE)
}

# cluster_export：clusterExport 默认从全局环境取变量，而各步骤在 local({}) 中运行。
# 这里把所需对象复制到独立环境，并把导出函数的闭包环境重定位到该环境，
# 避免序列化整个步骤环境（含大对象）导致 worker 崩溃。
cluster_export <- function(cl, varlist, src = parent.frame()) {
  e <- new.env(parent = globalenv())
  for (v in varlist) assign(v, get(v, envir = src, inherits = TRUE), envir = e)
  for (v in varlist) {
    f <- e[[v]]
    if (is.function(f)) { environment(f) <- globalenv(); assign(v, f, envir = e) }
  }
  parallel::clusterExport(cl, varlist, envir = e)
}

# 传给 worker 的函数若闭包指向步骤局部环境，会把整个局部环境（含大对象）序列化给每个 worker，
# 导致 worker 内存耗尽。这里统一把待发送函数的闭包环境指向 globalenv（导出的对象都赋在 worker 全局环境）。
local_par <- function(fun) { if (is.function(fun)) environment(fun) <- globalenv(); fun }
parLapply    <- function(cl, X, fun, ...) parallel::parLapply(cl, X, local_par(fun), ...)
parLapplyLB  <- function(cl, X, fun, ...) parallel::parLapplyLB(cl, X, local_par(fun), ...)


PROJ <- file.path(ROOT, "王潼歆研究_投稿版_NatCommun(2)", "王潼歆研究_投稿版_NatCommun")
# helpers_riskset.R —— 疾病特异性风险集（landmark、排除表型、性别适用性）。
build_riskset <- function(base_cohort, p, p_sex, dx_first, ex_long, extra_vars = character(0)) {
  d <- if (p_sex == "males") base_cohort[Sex == 1] else if (p_sex == "females") base_cohort[Sex == 0] else copy(base_cohort)
  d <- copy(d)
  tg <- dx_first[.(p), .(f.eid, event_date = first_date), nomatch = 0]
  d <- merge(d, tg, by = "f.eid", all.x = TRUE)
  bad <- d[!is.na(event_date) & event_date <= landmark, f.eid]
  ex <- ex_long[.(p), exclude_phecode, nomatch = 0]
  if (length(ex)) {
    e <- dx_first[J(ex), nomatch = 0][, .(ed = min(first_date)), by = f.eid]
    e <- merge(e, d[, .(f.eid, landmark)], by = "f.eid"); bad <- c(bad, e[ed <= landmark, f.eid])
  }
  bad <- c(bad, d[!is.na(death_date) & death_date <= landmark, f.eid])
  d <- d[!(f.eid %chin% unique(bad)) & censor_date > landmark]
  d[, event := as.integer(!is.na(event_date) & event_date > landmark & event_date <= censor_date)]
  d[, fu := as.numeric(fifelse(event == 1L, event_date, censor_date) - landmark) / 365.25]
  d <- d[fu > 0]
  covs <- if (p_sex == "both_sexes") COVARS else setdiff(COVARS, "Sex")
  for (v in intersect(covs, FACTOR_VARS)) d[[v]] <- factor(d[[v]])
  list(d = d, covs = covs)
}
prep_base <- function(coh, scores) {
  b <- merge(coh, scores[, .(f.eid, split, PMBS)], by = "f.eid")
  for (v in c("Date_of_attending0", "death_date", "censor_date")) b[[v]] <- as.IDate(b[[v]])
  b[, landmark := Date_of_attending0 + LAG_DAYS]
  b[censor_date > landmark]
}

# ============================================================================
# STEP 01  01_build_cohort.R  (cohort construction, MBS, baseline tables)
# ============================================================================
Sys.setenv(STEP = "01_build_cohort")
t_step <- Sys.time()
local({
# 01_build_cohort.R —— 从原始 UKB 子集重建基线变量、MBS（修订定义）、诊断长表
library(dplyr); library(lubridate)
t0 <- Sys.time()

# ---- 1. 读取需要的列 ----------------------------------------------------------
hdr <- names(fread(RAW_SUBSET, nrows = 0))
pick <- function(prefix, inst = NULL) {
  x <- hdr[startsWith(hdr, paste0(prefix, "."))]
  if (!is.null(inst)) x <- x[startsWith(x, paste0(prefix, ".", inst, "."))]
  x
}
single <- c("f.eid", "f.31.0.0", "f.21003.0.0", "f.1558.0.0", "f.21001.0.0", "f.23104.0.0", "f.30740.0.0",
            "f.21000.0.0", "f.22189.0.0", "f.20116.0.0", "f.22032.0.0", "f.6138.0.0", "f.30750.0.0",
            "f.2443.0.0", "f.4079.0.0", "f.4079.0.1", "f.4080.0.0", "f.4080.0.1", "f.30870.0.0",
            "f.30760.0.0", "f.48.0.0", "f.53.0.0", "f.40000.0.0", "f.191.0.0", "f.42039.0.0")
stopifnot(all(single %in% hdr))
cols <- unique(c(single, pick("f.20003", 0), pick("f.6153", 0), pick("f.6177", 0), pick("f.20002", 0),
                 pick("f.41270"), pick("f.41271"), pick("f.41280"), pick("f.41281"),
                 pick("f.40001"), pick("f.40002"), pick("f.40005"), pick("f.40006")))
log_msg("reading ", length(cols), " columns from raw subset (12 GB) ...")
raw <- fread(RAW_SUBSET, select = cols, colClasses = list(character = c("f.eid")))
log_msg("raw rows: ", nrow(raw))

dcols <- c("f.53.0.0", "f.40000.0.0", "f.191.0.0", pick("f.41280"), pick("f.41281"), pick("f.40005"))
for (v in dcols) set(raw, j = v, value = as.IDate(raw[[v]]))

# ---- 2. 诊断长表：HES(ICD10/ICD9) + 癌症登记 + 死亡登记 ------------------------
mk_long <- function(codes, dates, src) {
  stopifnot(length(codes) == length(dates))
  x <- melt(raw[, c("f.eid", codes, dates), with = FALSE], id.vars = "f.eid",
            measure.vars = list(codes, dates), value.name = c("icd_dia", "icd_date"))
  x <- x[!is.na(icd_date) & !is.na(icd_dia) & icd_dia != ""]
  x[, `:=`(variable = NULL, source = src)]
  x
}
hes10 <- mk_long(pick("f.41270"), pick("f.41280"), "HES")
hes9  <- mk_long(pick("f.41271"), pick("f.41281"), "HES")
log_msg("HES records: ", nrow(hes10) + nrow(hes9))
canc <- mk_long(pick("f.40006"), pick("f.40005"), "CancerReg")
log_msg("cancer registry records: ", nrow(canc))
# 死亡登记：主要/次要死因 + 死亡日期
dth_codes <- c(pick("f.40001"), pick("f.40002"))
dth <- melt(raw[!is.na(f.40000.0.0), c("f.eid", "f.40000.0.0", dth_codes), with = FALSE],
            id.vars = c("f.eid", "f.40000.0.0"), measure.vars = dth_codes, value.name = "icd_dia")
dth <- dth[!is.na(icd_dia) & icd_dia != ""][, .(f.eid, icd_dia, icd_date = f.40000.0.0, source = "DeathReg")]
log_msg("death registry records: ", nrow(dth))
dia <- rbindlist(list(hes10, hes9, canc, dth), use.names = TRUE)
rm(hes10, hes9, canc, dth); gc()
fwrite(dia, file.path(DATA, "UKB_dia_long.csv.gz"))

# ---- 3. 基线变量 ---------------------------------------------------------------
ukb <- raw[, c(single, pick("f.20003", 0), pick("f.6153", 0), pick("f.6177", 0), pick("f.20002", 0)), with = FALSE]
rm(raw); gc()
setnames(ukb, c("f.31.0.0", "f.21003.0.0", "f.1558.0.0", "f.21001.0.0", "f.23104.0.0", "f.30740.0.0",
                "f.21000.0.0", "f.22189.0.0", "f.20116.0.0", "f.22032.0.0", "f.6138.0.0", "f.30750.0.0",
                "f.2443.0.0", "f.4079.0.0", "f.4079.0.1", "f.4080.0.0", "f.4080.0.1", "f.30870.0.0",
                "f.30760.0.0", "f.48.0.0", "f.53.0.0", "f.40000.0.0", "f.191.0.0"),
         c("Sex", "Age", "Alcohol_intake_frequency", "BMI_21001", "BMI_23104", "Glucose",
           "Ethnic_background", "Townsend_deprivation_index", "Smoking_status", "Ipaq_activity_group", "Education",
           "Glycated_hemoglobin", "DM_status", "Dbp1", "Dbp2", "Sbp1", "Sbp2", "Triglycerides",
           "HDL", "WC", "Date_of_attending0", "death_date", "lost_fu_date"))
names(ukb) <- sub("^f[.]20003[.]0[.]", "medication_code0.", names(ukb))
ukb[, BMI := fifelse(!is.na(BMI_21001), BMI_21001, BMI_23104)]

# GP 处方/诊断（每人取最早日期；与原分析一致：基线前记录才算）
rd_drug <- function(f, nm) {
  x <- fread(file.path(GP_DIR, f)); setnames(x, names(x)[1], "f.eid")
  x[, f.eid := as.character(f.eid)]
  x[, issue_date := as.IDate(issue_date)]
  x <- x[, .(d = min(issue_date, na.rm = TRUE)), by = f.eid]
  setnames(x, "d", nm); x
}
rd_clin <- function(f, nm) {
  x <- fread(file.path(GP_DIR, f)); x[, f.eid := as.character(eid)]
  x <- x[, .(d = min(as.IDate(event_dt), na.rm = TRUE)), by = f.eid]
  setnames(x, "d", nm); x
}
gpd <- list(rd_drug("gp_hypertension.csv.gz", "hypertension"), rd_drug("gp_dm.csv.gz", "diabetes"),
            rd_drug("gp_statins.csv.gz", "statins"), rd_drug("gp_Fibrate.csv.gz", "Fibrate"),
            rd_drug("gp_Ezetimibe.csv.gz", "Ezetimibe"), rd_drug("gp_Omega_3.csv.gz", "Omega_3"),
            rd_drug("gp_Nicotinic.csv.gz", "Nicotinic"), rd_drug("gp_other_lipids_lowing.csv.gz", "other_lipid"))
gpc <- list(rd_clin("gp_clinical_t2dm.csv.gz", "gp_t2dm"), rd_clin("gp_clinical_t1dm.csv.gz", "gp_t1dm"),
            rd_clin("gp_clinical_hyperbp.csv.gz", "gp_hyperbp"), rd_clin("gp_clinical_hypertg.csv.gz", "gp_hypertg"),
            rd_clin("gp_clinical_hypercho.csv.gz", "gp_hypercho"))
for (g in c(gpd, gpc)) ukb <- merge(ukb, g, by = "f.eid", all.x = TRUE, sort = FALSE)
stopifnot(!anyDuplicated(ukb$f.eid))
before <- function(d) !is.na(d) & d <= ukb$Date_of_attending0
ukb[, `:=`(gp_drug_bp = before(hypertension), gp_drug_dm = before(diabetes),
           gp_drug_cho = before(statins) | before(Ezetimibe) | before(Omega_3) | before(other_lipid),
           gp_drug_tg = before(Fibrate) | before(Nicotinic),
           gp_dx_t2dm = before(gp_t2dm), gp_dx_t1dm = before(gp_t1dm), gp_dx_hbp = before(gp_hyperbp),
           gp_dx_htg = before(gp_hypertg))]
ukb[, if_statin_any := before(statins)]
ukb[, has_gp_data := !is.na(f.42039.0.0)]

# 访谈/触摸屏用药
drug <- fread(MED_FILE)
code_of <- function(cats) drug[drug_category %in% cats, ukb_coding]
medcols <- grep("^medication_code0[.]", names(ukb), value = TRUE)
any_med <- function(codes) {
  m <- as.matrix(ukb[, ..medcols]); r <- matrix(m %in% codes, nrow = nrow(m)); rowSums(r) > 0
}
ts_cols <- grep("^f[.](6153|6177)[.]0[.]", names(ukb), value = TRUE)
any_ts <- function(val) { m <- as.matrix(ukb[, ..ts_cols]); rowSums(matrix(m %in% val, nrow = nrow(m))) > 0 }
ukb[, `:=`(drug_bp = any_med(code_of("hypertension")) | gp_drug_bp | any_ts(2),
           drug_dm = any_med(code_of("diabetes")) | gp_drug_dm | any_ts(3),
           drug_cho = any_med(code_of(c("statin", "omega_3", "ezetimibe", "other_lipids_lowing"))) | gp_drug_cho | any_ts(1),
           drug_tg = any_med(code_of(c("fibrates", "Niacin"))) | gp_drug_tg)]

# 基线 ICD（仅 HES 住院，日期 ≤ 基线）
base_dx <- function(codes) {
  x <- dia[source == "HES" & icd_dia %in% codes]
  x <- merge(x, ukb[, .(f.eid, Date_of_attending0)], by = "f.eid")
  unique(x[icd_date <= Date_of_attending0, .(f.eid)])$f.eid
}
ukb[, `:=`(icd_prediab = f.eid %in% base_dx("R730"),
           icd_t1dm = f.eid %in% base_dx(paste0("E10", 0:9)),
           icd_t2dm = f.eid %in% base_dx(c(paste0("E11", 0:9), "250")),
           icd_htn = f.eid %in% base_dx(c("I10", "I110", "I119", "I120", "I129", "I130", "I131", "I132", "I139", "4019")),
           icd_htg = f.eid %in% base_dx(c("E781", "E782", "2721")))]
sr <- grep("^f[.]20002[.]0[.]", names(ukb), value = TRUE)
sr_has <- function(v) { m <- as.matrix(ukb[, ..sr]); rowSums(matrix(m %in% v, nrow = nrow(m))) > 0 }
ukb[, `:=`(sr_t2dm = sr_has(1223), sr_t1dm = sr_has(1222), sr_htn = sr_has(c(1065, 1072)))]

# ---- 4. 血糖状态-----------------------------------
ukb[, t2dm_flag := (!is.na(Glucose) & Glucose >= 11.1) | (!is.na(Glycated_hemoglobin) & Glycated_hemoglobin >= 48) |
      (!is.na(DM_status) & DM_status == 1) | icd_t2dm | drug_dm | gp_dx_t2dm | sr_t2dm]
ukb[, glucose_status := fcase(
  icd_t1dm | gp_dx_t1dm | sr_t1dm, 3L,
  t2dm_flag, 2L,
  icd_prediab | (!is.na(Glucose) & Glucose >= 7.8 & Glucose < 11.1) |
    (!is.na(Glycated_hemoglobin) & Glycated_hemoglobin >= 39 & Glycated_hemoglobin < 48), 1L,
  is.na(Glucose) & is.na(Glycated_hemoglobin), NA_integer_,
  default = 0L)]

# ---- 5. MBS 五个成分 -----------------------------------------------------------
ukb[, `:=`(sbp = rowMeans(cbind(Sbp1, Sbp2), na.rm = TRUE), dbp = rowMeans(cbind(Dbp1, Dbp2), na.rm = TRUE))]
ukb[is.nan(sbp), sbp := NA_real_]; ukb[is.nan(dbp), dbp := NA_real_]
na_or <- function(a, b) fifelse(a %in% TRUE | b %in% TRUE, TRUE, fifelse(is.na(a) | is.na(b), NA, FALSE))
ukb[, c1_adip := na_or(BMI >= 25, fifelse(Sex == 0, WC >= 80, WC >= 94))]
ukb[, c2_gluc_new := glucose_status %in% c(1L, 2L, 3L)]; ukb[is.na(glucose_status), c2_gluc_new := NA]
ukb[, c2_gluc_legacy := glucose_status %in% c(1L, 2L)];  ukb[is.na(glucose_status), c2_gluc_legacy := NA]
ukb[, htn_other := icd_htn | gp_dx_hbp | sr_htn]
ukb[, c3_bp := fcase(drug_bp | htn_other, TRUE, (!is.na(dbp) & dbp >= 85) | (!is.na(sbp) & sbp >= 130), TRUE,
                     is.na(dbp) & is.na(sbp), NA, default = FALSE)]
ukb[, c4_tg := fcase(drug_tg | icd_htg | gp_dx_htg, TRUE, !is.na(Triglycerides) & Triglycerides >= 1.7, TRUE,
                     is.na(Triglycerides), NA, default = FALSE)]
hdl_low <- ukb[, fifelse(Sex == 0, HDL <= 1.3, HDL <= 1.0)]
ukb[, c5_hdl_new := hdl_low]                                  # 修订：仅看 HDL 浓度
ukb[, c5_hdl_legacy := fcase(hdl_low %in% TRUE | drug_cho, TRUE, is.na(hdl_low), NA, default = FALSE)]
ukb[, `:=`(MBS_na_new = rowSums(is.na(cbind(c1_adip, c2_gluc_new, c3_bp, c4_tg, c5_hdl_new))),
           MBS_na_legacy = rowSums(is.na(cbind(c1_adip, c2_gluc_legacy, c3_bp, c4_tg, c5_hdl_legacy))))]
ukb[, MBS := as.integer(c1_adip) + as.integer(c2_gluc_new) + as.integer(c3_bp) + as.integer(c4_tg) + as.integer(c5_hdl_new)]
ukb[, MBS_legacy := as.integer(c1_adip) + as.integer(c2_gluc_legacy) + as.integer(c3_bp) + as.integer(c4_tg) + as.integer(c5_hdl_legacy)]
ukb[MBS_na_new > 0, MBS := NA_integer_]; ukb[MBS_na_legacy > 0, MBS_legacy := NA_integer_]

# ---- 6. 纳排与协变量 -----------------------------------------------------------
n0 <- nrow(ukb)
coh <- ukb[!is.na(MBS)]
n1 <- nrow(coh)
coh[, `:=`(
  White_race = fcase(Ethnic_background %in% c(1, 1001, 1002, 1003), 1, Ethnic_background %in% c(-3, -1) | is.na(Ethnic_background), 2, default = 0),
  Smoking_status = fifelse(Smoking_status == -3 | is.na(Smoking_status), 3, as.numeric(Smoking_status)),
  Alcohol_intake_frequency2 = fcase(Alcohol_intake_frequency %in% c(5, 6), 0, Alcohol_intake_frequency %in% c(2, 3, 4), 1,
                                    Alcohol_intake_frequency == 1, 2, default = 3),
  Education = fcase(Education == -7, 7, Education == -3 | is.na(Education), 8, default = as.numeric(Education)),
  Ipaq_activity_group = fifelse(is.na(Ipaq_activity_group), 3, as.numeric(Ipaq_activity_group)))]
tdi_mean <- mean(coh$Townsend_deprivation_index, na.rm = TRUE)   # 纳排后人群均值（须在子集赋值之外计算）
coh[is.na(Townsend_deprivation_index), Townsend_deprivation_index := tdi_mean]
stopifnot(!anyNA(coh[, ..COVARS]))   # 协变量必须无缺失
coh[, MBS_group := fcase(MBS <= 1, "MH", MBS == 2, "LMB", MBS >= 3, "HMB")]
coh[, MBS_group_legacy := fcase(MBS_legacy <= 1, "MH", MBS_legacy == 2, "LMB", MBS_legacy >= 3, "HMB")]
# 失访者不再整体排除，改为在失访日期删失（避免依赖未来信息的排除）
coh[, censor_date := pmin(death_date, lost_fu_date, ADMIN_END, na.rm = TRUE)]
n_lost <- coh[!is.na(lost_fu_date), .N]
log_msg("N raw=", n0, "; with complete MBS(new)=", n1, "; lost-to-follow-up kept & censored=", n_lost)
fwrite(coh, file.path(DATA, "cohort.csv.gz"))

# ---- 7. 流程计数表（供 Supplementary Fig. 1 使用）--------------------------------
flow <- data.table(step = c("UKB participants", "Excluded: incomplete MBS components", "Analysed (MBS complete)",
                            "  of whom lost to follow-up (censored at that date)"),
                   n = c(n0, n0 - n1, n1, n_lost))
fwrite(flow, file.path(TAB, "S01_flow.csv"))
log_msg("done in ", round(difftime(Sys.time(), t0, units = "mins"), 1), " min")
})
log_msg("step 01_build_cohort.R done in ", round(as.numeric(difftime(Sys.time(), t_step, units = "mins")), 1), " min")

# ============================================================================
# STEP 02  02_outcomes.R  (PheCode outcomes and risk sets)
# ============================================================================
Sys.setenv(STEP = "02_outcomes")
t_step <- Sys.time()
local({
# 02_outcomes.R —— ICD→PheCode 映射、首次诊断日期、结局筛选（≥100 例）
t0 <- Sys.time()

coh <- fread(file.path(DATA, "cohort.csv.gz"), colClasses = list(character = "f.eid"))
dia <- fread(file.path(DATA, "UKB_dia_long.csv.gz"), colClasses = list(character = c("f.eid", "icd_dia")))
dia <- dia[f.eid %chin% coh$f.eid]
dia[, icd_date := as.IDate(icd_date)]
dia[, icd_code := toupper(gsub("[[:space:].]", "", trimws(icd_dia)))]
# 删除死亡之后的诊断记录
dia <- merge(dia, coh[, .(f.eid, death_date)], by = "f.eid")
dia <- dia[is.na(death_date) | icd_date <= death_date]

pm <- fread(ICD_MAP, colClasses = list(character = "phecode"))
pm[, phecode := normalize_phecode(phecode)]
pm_long <- pm[!is.na(icd_codes) & icd_codes != "",
              .(icd_code = toupper(gsub("[[:space:].]", "", trimws(unlist(strsplit(icd_codes, ",", fixed = TRUE)))))),
              by = .(phecode, sex, description, group, exclude_phecodes)]
pm_long <- unique(pm_long[icd_code != ""])
log_msg("map: ", uniqueN(pm_long$phecode), " phecodes; ", uniqueN(pm_long$icd_code), " ICD codes")

dia[, mapped := icd_code %chin% pm_long$icd_code]
cov_tab <- dia[, .(n_records = .N), by = .(source, mapped)]
fwrite(cov_tab, file.path(TAB, "S02_icd_mapping_coverage.csv"))
unm <- dia[mapped == FALSE, .(n_records = .N, n_participants = uniqueN(f.eid)), by = icd_code][order(-n_records)]
fwrite(unm, file.path(TAB, "S02_icd_unmapped_to_phecode.csv"))

pd <- merge(pm_long, dia[mapped == TRUE, .(f.eid, icd_code, icd_date, source)], by = "icd_code", allow.cartesian = TRUE)
dx_all <- pd[, .(first_date = min(icd_date)), by = .(f.eid, phecode)]
log_msg("participant x phecode rows: ", nrow(dx_all), "; phecodes seen: ", uniqueN(dx_all$phecode))
# 各来源首次诊断贡献（描述用）
src_tab <- pd[, .(first_date = min(icd_date)), by = .(f.eid, phecode, source)]
src_first <- merge(src_tab, dx_all, by = c("f.eid", "phecode", "first_date"))
fwrite(src_first[, .N, by = source], file.path(TAB, "S02_first_diagnosis_source.csv"))

# 性别不一致清理
sexinfo <- coh[, .(f.eid, Sex)]
meta <- unique(pm_long[, .(phecode, sex, description, group, exclude_phecodes)])
dx_all <- merge(dx_all, meta[, .(phecode, p_sex = sex)], by = "phecode")
dx_all <- merge(dx_all, sexinfo, by = "f.eid")
mis <- dx_all[p_sex %in% c("males", "females") & ((Sex == 0 & p_sex == "males") | (Sex == 1 & p_sex == "females"))]
log_msg("sex-mismatched records removed: ", nrow(mis))
#sex-mismatched records removed: 1251 
dx_first <- dx_all[!mis, on = .(f.eid, phecode)][, .(f.eid, phecode, first_date)]
setkey(dx_first, phecode)

# ---- 候选结局 -----------------------------------------------------------------
excl_groups <- c("injuries & poisonings", "symptoms", "pregnancy complications", "congenital anomalies")
num <- as.numeric(meta$phecode)
mbs_rel <- meta$phecode %in% normalize_phecode(c(277.5, 277.51)) | floor(num) %in% c(249, 250, 272, 278, 401, 402, 403, 404, 405)
meta[, `:=`(excl_group = group %in% excl_groups, mbs_related = mbs_rel)]
fwrite(meta[mbs_related == TRUE], file.path(TAB, "S02_mbs_related_excluded_phecodes.csv"))
log_msg("excluded groups phecodes: ", meta[excl_group == TRUE, .N], "; MBS-related: ", meta[mbs_related == TRUE & excl_group == FALSE, .N])
target_info <- meta[excl_group == FALSE & mbs_related == FALSE & phecode %in% dx_first$phecode]
target_info[, outcome_sex := sex]
ex_long <- target_info[!is.na(exclude_phecodes) & exclude_phecodes != "",
                       .(exclude_phecode = normalize_phecode(trimws(unlist(strsplit(exclude_phecodes, ",", fixed = TRUE))))),
                       by = .(target_phecode = phecode)]
ex_long <- unique(ex_long[!is.na(exclude_phecode) & target_phecode != exclude_phecode])

base <- coh[, .(f.eid, baseline = as.IDate(Date_of_attending0), death_date = as.IDate(death_date),
                censor_date = as.IDate(censor_date), Sex, MBS_group)]
base[, landmark := baseline + LAG_DAYS]
setkey(ex_long, target_phecode)

riskset_counts <- function(p, p_sex) {
  b <- if (p_sex == "males") base[Sex == 1] else if (p_sex == "females") base[Sex == 0] else base
  tg <- dx_first[.(p), .(f.eid, event_date = first_date), nomatch = 0]
  d <- merge(b, tg, by = "f.eid", all.x = TRUE)
  bad <- d[!is.na(event_date) & event_date <= landmark, f.eid]
  ex <- ex_long[.(p), exclude_phecode, nomatch = 0]
  if (length(ex)) {
    e <- dx_first[J(ex), nomatch = 0][, .(ed = min(first_date)), by = f.eid]
    e <- merge(e, b[, .(f.eid, landmark)], by = "f.eid")
    bad <- c(bad, e[ed <= landmark, f.eid])
  }
  bad <- c(bad, d[!is.na(death_date) & death_date <= landmark, f.eid])
  d[, elig := !(f.eid %chin% unique(bad)) & censor_date > landmark]
  d[, ev := elig & !is.na(event_date) & event_date > landmark & event_date <= censor_date]
  data.table(phecode = p, cox_cases = d[ev == TRUE, .N], cox_total = d[elig == TRUE, .N],
             MH_cases = d[ev & MBS_group == "MH", .N], LMB_cases = d[ev & MBS_group == "LMB", .N],
             HMB_cases = d[ev & MBS_group == "HMB", .N])
}
library(parallel)
# 建集群前释放本步骤不再需要的大对象（独立脚本里它们在全局环境，合并后需显式清理）
rm(dia, pd, dx_all, src_tab, src_first, cov_tab, unm, pm, pm_long, mis, sexinfo, meta, coh)
gc()
cl <- makeCluster(N_CORES, outfile = file.path(LOG, "workers_step02.log"))
cluster_export(cl, c("base", "dx_first", "ex_long", "riskset_counts", "target_info"))
clusterEvalQ(cl, library(data.table))
rm(base, riskset_counts); gc()
res <- parLapply(cl, seq_len(nrow(target_info)), function(i) riskset_counts(target_info$phecode[i], target_info$outcome_sex[i]))
stopCluster(cl)
pc <- merge(target_info[, .(phecode, description, group, outcome_sex)], rbindlist(res), by = "phecode")
fwrite(pc, file.path(TAB, "S02_phecode_cases_all.csv"))
pc100 <- pc[cox_cases >= 100][order(phecode)]
fwrite(pc100, file.path(DATA, "phecode_cases_incident100.csv"))
fwrite(pc100, file.path(TAB, "S02_phecode_cases_incident100.csv"))
fwrite(dx_first, file.path(DATA, "dx_first.csv"))
fwrite(ex_long, file.path(DATA, "phecode_exclude_long.csv"))

cat_tab <- pc100[, .(Phenotypes_n = .N, Cases_min = as.numeric(min(cox_cases)), Cases_median = as.numeric(median(cox_cases)),
                     Cases_mean = round(mean(cox_cases), 1), Cases_max = max(cox_cases)), by = .(Disease_category = group)][order(Disease_category)]
fwrite(cat_tab, file.path(TAB, "S02_disease_category_table.csv"))
log_msg("candidate phecodes: ", nrow(pc), "; with >=100 incident cases: ", nrow(pc100))
log_msg("done in ", round(difftime(Sys.time(), t0, units = "mins"), 1), " min")
#candidate phecodes: 1373; with >=100 incident cases: 1100 
})
log_msg("step 02_outcomes.R done in ", round(as.numeric(difftime(Sys.time(), t_step, units = "mins")), 1), " min")

# ============================================================================
# STEP 03  03_phewas.R  (phenome-wide Cox models)
# ============================================================================
Sys.setenv(STEP = "03_phewas")
t_step <- Sys.time()
local({
# 03_phewas.R —— MBS 与 PheCode 结局的全表型 Cox 回归（并行）
library(parallel); library(splines)
t0 <- Sys.time()

coh <- fread(file.path(DATA, "cohort.csv.gz"), colClasses = list(character = "f.eid"))
pc <- fread(file.path(DATA, "phecode_cases_incident100.csv"), colClasses = list(character = "phecode"))
dx_first <- fread(file.path(DATA, "dx_first.csv"), colClasses = list(character = c("f.eid", "phecode")))
dx_first[, first_date := as.IDate(first_date)]; setkey(dx_first, phecode)
ex_long <- fread(file.path(DATA, "phecode_exclude_long.csv"), colClasses = "character"); setkey(ex_long, target_phecode)

base <- coh[, c("f.eid", "Date_of_attending0", "death_date", "censor_date", "MBS", "MBS_legacy", "MBS_group", COVARS), with = FALSE]
setnames(base, "Date_of_attending0", "baseline")
for (v in c("baseline", "death_date", "censor_date")) base[[v]] <- as.IDate(base[[v]])
base[, landmark := baseline + LAG_DAYS]
base[, MBS_group := factor(MBS_group, levels = c("MH", "LMB", "HMB"))]

run_one <- function(i) {
  p <- pc$phecode[i]; p_sex <- pc$outcome_sex[i]
  d <- if (p_sex == "males") copy(base[Sex == 1]) else if (p_sex == "females") copy(base[Sex == 0]) else copy(base)
  tg <- dx_first[.(p), .(f.eid, event_date = first_date), nomatch = 0]
  d <- merge(d, tg, by = "f.eid", all.x = TRUE)
  bad <- d[!is.na(event_date) & event_date <= landmark, f.eid]
  ex <- ex_long[.(p), exclude_phecode, nomatch = 0]
  if (length(ex)) {
    e <- dx_first[J(ex), nomatch = 0][, .(ed = min(first_date)), by = f.eid]
    e <- merge(e, d[, .(f.eid, landmark)], by = "f.eid"); bad <- c(bad, e[ed <= landmark, f.eid])
  }
  bad <- c(bad, d[!is.na(death_date) & death_date <= landmark, f.eid])
  d <- d[!(f.eid %chin% unique(bad)) & censor_date > landmark]
  d[, event := as.integer(!is.na(event_date) & event_date > landmark & event_date <= censor_date)]
  d[, end_date := fifelse(event == 1L, event_date, censor_date)]
  d[, fu := as.numeric(end_date - landmark) / 365.25]
  d <- d[fu > 0]
  covs <- if (p_sex == "both_sexes") COVARS else setdiff(COVARS, "Sex")
  for (v in intersect(covs, FACTOR_VARS)) d[[v]] <- droplevels(factor(d[[v]]))
  covs <- covs[sapply(covs, function(v) uniqueN(d[[v]]) > 1)]
  covs_sp <- sub("^Age$", "ns(Age, df = 3)", covs)
  base_row <- data.table(phecode = p, description = pc$description[i], group = pc$group[i], outcome_sex = p_sex,
                         n = nrow(d), events = sum(d$event),
                         MH_n = d[MBS_group == "MH", .N], LMB_n = d[MBS_group == "LMB", .N], HMB_n = d[MBS_group == "HMB", .N],
                         MH_cases = d[MBS_group == "MH", sum(event)], LMB_cases = d[MBS_group == "LMB", sum(event)],
                         HMB_cases = d[MBS_group == "HMB", sum(event)],
                         fu_median = median(d$fu))
  fit_cox <- function(rhs, term) {
    f <- as.formula(paste("Surv(fu, event) ~", paste(c(rhs, covs_sp_or_covs), collapse = " + ")))
    tryCatch(coxph(f, data = d, ties = "efron"), error = function(e) NULL)
  }
  out <- list()
  one <- function(term_rhs, covlist, label, zph = FALSE) {
    f <- as.formula(paste("Surv(fu, event) ~", paste(c(term_rhs, covlist), collapse = " + ")))
    fit <- tryCatch(coxph(f, data = d, ties = "efron"), error = function(e) NULL)
    if (is.null(fit)) return(data.table(model = label, term = NA_character_, HR = NA_real_, lower95 = NA_real_,
                                        upper95 = NA_real_, p_value = NA_real_, PH_p = NA_real_))
    ci <- summary(fit)$conf.int; co <- summary(fit)$coefficients
    rows <- grep(paste0("^", term_rhs), rownames(ci))
    ph <- NA_real_
    if (zph) {
      z <- tryCatch(cox.zph(fit, terms = FALSE), error = function(e) NULL)
      if (!is.null(z)) ph <- as.numeric(z$table[rownames(z$table)[match(rownames(ci)[rows[1]], rownames(z$table))], "p"])
    }
    data.table(model = label, term = rownames(ci)[rows], HR = ci[rows, "exp(coef)"], lower95 = ci[rows, "lower .95"],
               upper95 = ci[rows, "upper .95"], p_value = co[rows, "Pr(>|z|)"], PH_p = ph)
  }
  if (base_row$events >= 100) {
    out[[1]] <- one("MBS", covs, "continuous", zph = TRUE)
    out[[2]] <- one("MBS_group", covs, "group", zph = FALSE)
    out[[3]] <- one("MBS", covs_sp, "continuous_ageSpline")
    out[[4]] <- one("MBS_legacy", covs, "continuous_legacyMBS")
  }
  res <- rbindlist(out, fill = TRUE)
  if (nrow(res)) cbind(base_row, res) else base_row
}

log_msg("start PheWAS Cox: ", nrow(pc), " phecodes on ", N_CORES, " cores")
cl <- makeCluster(N_CORES)
cluster_export(cl, c("base", "pc", "dx_first", "ex_long", "COVARS", "FACTOR_VARS", "run_one"))
clusterEvalQ(cl, { library(data.table); library(survival); library(splines) })
ord <- order(-pc$cox_cases)   # 大任务优先，负载均衡
res <- parLapplyLB(cl, ord, run_one)
stopCluster(cl)
all <- rbindlist(res, fill = TRUE)
fwrite(all, file.path(DATA, "phewas_raw.csv"))

all[, FDR := p.adjust(p_value, method = "BH"), by = .(model, term)]
all[, sig := !is.na(FDR) & FDR < 0.05]
fwrite(all, file.path(TAB, "S03_phewas_all_models.csv"))
cont <- all[model == "continuous"]
log_msg("continuous: tested=", nrow(cont), " FDR<0.05=", sum(cont$sig), " (HR>1: ", sum(cont$sig & cont$HR > 1),
        ", HR<1: ", sum(cont$sig & cont$HR < 1), ")")
for (tm in unique(all[model == "group", term])) log_msg("group ", tm, ": FDR<0.05=", sum(all[model == "group" & term == tm, sig]))
log_msg("PH p<0.05 (continuous): ", sum(cont$PH_p < 0.05, na.rm = TRUE), "; missing: ", sum(is.na(cont$PH_p)))
log_msg("done in ", round(difftime(Sys.time(), t0, units = "mins"), 1), " min")
})
log_msg("step 03_phewas.R done in ", round(as.numeric(difftime(Sys.time(), t_step, units = "mins")), 1), " min")

# ============================================================================
# STEP 04  03b_ph_check.R  (proportional-hazards check)
# ============================================================================
Sys.setenv(STEP = "03b_ph_check")
t_step <- Sys.time()
local({
# 03b_ph_check.R —— 补充比例风险检验：主模型中 206 个终点的 cox.zph 因罕见协变量水平导致奇异矩阵而失败；
# 此处用简化模型（MBS + 年龄 + 性别）对全部终点统一检验 MBS 项
source(HELPER)
library(parallel)
coh <- fread(file.path(DATA, "cohort.csv.gz"), colClasses = list(character = "f.eid"))
pc <- fread(file.path(DATA, "phecode_cases_incident100.csv"), colClasses = list(character = "phecode"))
dx <- fread(file.path(DATA, "dx_first.csv"), colClasses = list(character = c("f.eid", "phecode"))); dx[, first_date := as.IDate(first_date)]; setkey(dx, phecode)
ex <- fread(file.path(DATA, "phecode_exclude_long.csv"), colClasses = "character"); setkey(ex, target_phecode)
b <- copy(coh); for (v in c("Date_of_attending0", "death_date", "censor_date")) b[[v]] <- as.IDate(b[[v]])
b[, landmark := Date_of_attending0 + LAG_DAYS]; b <- b[censor_date > landmark]
keep4 <- intersect(names(b), c("f.eid", "Date_of_attending0", "death_date", "censor_date", "landmark", "Sex", "MBS", COVARS))
b <- b[, ..keep4]   # 裁剪宽表（171 列），避免每个 worker 复制全表
one <- function(i) {
  p <- pc$phecode[i]; sx <- pc$outcome_sex[i]
  d <- build_riskset(b, p, sx, dx, ex)$d
  rhs <- if (sx == "both_sexes") "MBS + Age + Sex" else "MBS + Age"
  f <- tryCatch(coxph(as.formula(paste("Surv(fu, event) ~", rhs)), data = d), error = function(e) NULL)
  pp <- NA_real_
  if (!is.null(f)) { z <- tryCatch(cox.zph(f, terms = FALSE), error = function(e) NULL); if (!is.null(z)) pp <- as.numeric(z$table["MBS", "p"]) }
  data.table(phecode = p, PH_p_simple = pp)
}
cl <- makeCluster(N_CORES)
cluster_export(cl, c("b", "pc", "dx", "ex", "build_riskset", "one", "COVARS", "FACTOR_VARS"))
clusterEvalQ(cl, { library(data.table); library(survival) })
res <- rbindlist(parLapplyLB(cl, order(-pc$cox_cases), one)); stopCluster(cl)
fwrite(res, file.path(TAB, "S03_PH_check_simple_model.csv"))
log_msg("PH simple model: evaluable ", sum(!is.na(res$PH_p_simple)), "; p<0.05: ", sum(res$PH_p_simple < 0.05, na.rm = TRUE),
        " (", round(100 * mean(res$PH_p_simple < 0.05, na.rm = TRUE), 1), "%)")
})
log_msg("step 03b_ph_check.R done in ", round(as.numeric(difftime(Sys.time(), t_step, units = "mins")), 1), " min")

# ============================================================================
# STEP 05  04_proteomics.R  (proteomic QC, stability selection, ridge PMBS)
# ============================================================================
Sys.setenv(STEP = "04_proteomics")
t_step <- Sys.time()
local({
# 04_proteomics.R —— 蛋白质组质控、时间切分、特征筛选、稳定性选择、Ridge PMBS、留出验证
library(glmnet); library(caret); library(pROC); library(parallel)
t0 <- Sys.time(); set.seed(SEED)

# ---- 1. QC 与队列 --------------------------------------------------------------
pro <- fread(OLINK_FILE)
pcols0 <- setdiff(names(pro), "eid")
s_miss <- rowMeans(is.na(pro[, ..pcols0]))
n_olink <- nrow(pro); n_sample_drop <- sum(s_miss > 0.2)
pro <- pro[s_miss <= 0.2]
p_miss <- colMeans(is.na(pro[, ..pcols0]))
drop_p <- names(p_miss)[p_miss > 0.2]
pro <- pro[, setdiff(names(pro), drop_p), with = FALSE]
setnames(pro, "eid", "f.eid"); pro[, f.eid := as.character(f.eid)]
PROT <- setdiff(names(pro), "f.eid")
coh <- fread(file.path(DATA, "cohort.csv.gz"), colClasses = list(character = "f.eid"))
dat <- merge(coh, pro, by = "f.eid")
dat[, Date_of_attending0 := as.IDate(Date_of_attending0)]
med_date <- median(dat$Date_of_attending0)
dat[, split := fifelse(Date_of_attending0 < med_date, "Early", "Late")]
flow <- data.table(step = c("Participants with Olink data", "Excluded: >20% missing proteins", "After proteomic QC",
                            "Excluded: incomplete MBS components", "Proteomic analysis cohort", "Derivation (Early)",
                            "Validation (Late)", "Proteins measured", "Proteins excluded (>20% missing)", "Proteins analysed"),
                   n = c(n_olink, n_sample_drop, nrow(pro), nrow(pro) - nrow(dat), nrow(dat), sum(dat$split == "Early"),
                         sum(dat$split == "Late"), length(pcols0), length(drop_p), length(PROT)))
fwrite(flow, file.path(TAB, "S04_proteomic_flow.csv"))
log_msg("proteomic cohort N=", nrow(dat), "; median date=", as.character(med_date), "; dropped proteins: ", paste(drop_p, collapse = ","))

# ---- 2. Early 参数：均值填补 → 标准化（冻结）------------------------------------
E <- dat[split == "Early"]; L <- dat[split == "Late"]
imp_mean <- sapply(PROT, function(v) mean(E[[v]], na.rm = TRUE))
imp <- function(D) { M <- as.matrix(D[, ..PROT]); na <- is.na(M); M[na] <- rep(imp_mean, each = nrow(M))[na]; M }
ME <- imp(E); ML <- imp(L)
sc_mean <- colMeans(ME); sc_sd <- apply(ME, 2, sd)
stopifnot(all(sc_sd > 0))
ZE <- sweep(sweep(ME, 2, sc_mean), 2, sc_sd, "/"); ZL <- sweep(sweep(ML, 2, sc_mean), 2, sc_sd, "/")
fwrite(data.table(protein = PROT, imputation_mean = imp_mean, scaling_mean = sc_mean, scaling_sd = sc_sd),
       file.path(TAB, "S04_frozen_preprocessing_parameters.csv"))
age_m <- mean(E$Age); age_s <- sd(E$Age)
AE <- cbind(Age_z = (E$Age - age_m) / age_s, Male = E$Sex); AL <- cbind(Age_z = (L$Age - age_m) / age_s, Male = L$Sex)

# ---- 3. 单蛋白-MBS 回归（调整协变量；Frisch–Waugh 等价于逐个 lm）-----------------
cov_df <- E[, .(Sex = factor(Sex), Age, White_race = factor(White_race), Smoking_status = factor(Smoking_status),
                Alcohol = factor(Alcohol_intake_frequency2), Ipaq = factor(Ipaq_activity_group),
                Education = factor(Education), Townsend = Townsend_deprivation_index)]
Xc <- model.matrix(~ ., data = cov_df)
qrx <- qr(Xc); ry <- qr.resid(qrx, E$MBS); rz <- qr.resid(qrx, ZE)
dfres <- nrow(Xc) - qrx$rank - 1
beta <- colSums(rz * ry) / colSums(rz^2)
rss <- sum(ry^2) - beta^2 * colSums(rz^2)
se <- sqrt(rss / dfres / colSums(rz^2)); tval <- beta / se; pval <- 2 * pt(-abs(tval), dfres)
scr <- data.table(protein = PROT, beta = beta, se = se, t_value = tval, p_value = pval)
scr[, FDR := p.adjust(p_value, "BH")]; setorder(scr, FDR)
fwrite(scr, file.path(TAB, "S04_protein_MBS_linear_regression_all.csv"))
cand <- scr[FDR < 0.05, protein]
log_msg("candidates FDR<0.05: ", length(cand), " (pos ", sum(scr$FDR < 0.05 & scr$beta > 0), ", neg ", sum(scr$FDR < 0.05 & scr$beta < 0), ")")

# ---- 4. 相关性冗余过滤 ---------------------------------------------------------
cm <- cor(ZE[, cand]); rm_p <- findCorrelation(cm, cutoff = 0.90, exact = TRUE, names = TRUE)
keep <- setdiff(cand, rm_p)
fwrite(data.table(protein = rm_p), file.path(TAB, "S04_proteins_removed_by_correlation.csv"))
log_msg("correlation filter: removed ", length(rm_p), ", retained ", length(keep))

# ---- 5. 200 次 bootstrap Elastic Net 稳定性选择（年龄、性别为不惩罚协变量）---------
X_en <- cbind(ZE[, keep], AE); pf <- c(rep(1, length(keep)), 0, 0)
y <- E$MBS; B <- 200
boot_fun <- function(b) {
  set.seed(SEED + 1000 + b)
  idx <- sample.int(nrow(X_en), replace = TRUE)
  u <- unique(idx); set.seed(SEED + 2000 + b)
  fm <- setNames(caret::createFolds(factor(y[u]), k = 10, list = FALSE), as.character(u))
  fid <- as.integer(fm[as.character(idx)])
  cv <- glmnet::cv.glmnet(X_en[idx, ], y[idx], alpha = 0.5, foldid = fid, type.measure = "mse",
                          standardize = FALSE, penalty.factor = pf)
  cf <- as.matrix(coef(cv, s = "lambda.1se"))
  nm <- rownames(cf); sel <- nm[cf[, 1] != 0 & !nm %in% c("(Intercept)", "Age_z", "Male")]
  list(sel = sel, coef = cf[sel, 1], lam = c(cv$lambda.min, cv$lambda.1se), uniq = length(u))
}
cl <- makeCluster(min(N_CORES, 6L))   # bootstrap 每次重采样约 340 MB，限制 worker 数避免内存耗尽
cluster_export(cl, c("X_en", "y", "pf", "SEED"))
clusterEvalQ(cl, library(glmnet))
log_msg("bootstrap stability selection: B=", B, ", p=", ncol(X_en) - 2)
bo <- parLapplyLB(cl, seq_len(B), boot_fun)
stopCluster(cl)
cnt <- table(unlist(lapply(bo, `[[`, "sel")))
stab <- data.table(protein = keep)[, selection_count := as.integer(cnt[protein])][is.na(selection_count), selection_count := 0L]
stab[, selection_frequency := selection_count / B]
coefs <- rbindlist(lapply(seq_len(B), function(b) if (length(bo[[b]]$sel)) data.table(it = b, protein = bo[[b]]$sel, coefficient = unname(bo[[b]]$coef))))
cs <- coefs[, .(mean_coef = mean(coefficient), coef_SD = sd(coefficient), positive_fraction = mean(coefficient > 0)), by = protein]
stab <- merge(stab, cs, by = "protein", all.x = TRUE); setorder(stab, -selection_frequency)
fwrite(stab, file.path(TAB, "S04_bootstrap_selection_frequency.csv"))
fwrite(data.table(it = seq_len(B), lambda_min = sapply(bo, function(z) z$lam[1]), lambda_1se = sapply(bo, function(z) z$lam[2]),
                  n_selected = sapply(bo, function(z) length(z$sel)), unique_participants = sapply(bo, `[[`, "uniq")),
       file.path(TAB, "S04_bootstrap_iterations.csv"))
stable <- stab[selection_frequency >= 0.9, protein]
log_msg("stable proteins (>=90%): ", length(stable))

# ---- 6. Ridge（年龄、性别不惩罚）、10 折 OOF PMBS -----------------------------------
XR <- cbind(ZE[, stable], AE); pfr <- c(rep(1, length(stable)), 0, 0)
set.seed(SEED); fold <- caret::createFolds(factor(y), k = 10, list = FALSE)
cvr <- cv.glmnet(XR, y, alpha = 0, foldid = fold, type.measure = "mse", standardize = FALSE, penalty.factor = pfr)
lam <- cvr$lambda.min
cf <- as.matrix(coef(cvr, s = "lambda.min")); b0 <- cf["(Intercept)", 1]
bp <- cf[stable, 1]; b_age <- cf["Age_z", 1]; b_male <- cf["Male", 1]
log_msg("Ridge lambda.min=", signif(lam, 4), "; intercept=", round(b0, 4), "; age beta=", round(b_age, 4), "; male beta=", round(b_male, 4))
pm <- function(Z) as.numeric(Z[, stable] %*% bp)
PMBS_E_app <- pm(ZE)
# OOF PMBS：每折用 lambda.min 重新拟合，对留出折计算 PMBS 与完整预测值
oof_pmbs <- numeric(nrow(XR)); oof_pred <- numeric(nrow(XR))
for (k in 1:10) {
  tr <- fold != k
  f <- glmnet(XR[tr, ], y[tr], alpha = 0, lambda = lam, standardize = FALSE, penalty.factor = pfr)
  cc <- as.matrix(coef(f));
  oof_pmbs[!tr] <- as.numeric(XR[!tr, stable] %*% cc[stable, 1])
  oof_pred[!tr] <- as.numeric(cc["(Intercept)", 1] + XR[!tr, ] %*% cc[c(stable, "Age_z", "Male"), 1])
}
metrics <- function(o, p) data.table(N = length(o), R2 = 1 - sum((o - p)^2) / sum((o - mean(o))^2), Pearson_r = cor(o, p),
                                      RMSE = sqrt(mean((o - p)^2)), MAE = mean(abs(o - p)))
pred_E_app <- b0 + as.numeric(XR[, c(stable, "Age_z", "Male")] %*% c(bp, b_age, b_male))
# 基线对照：仅年龄+性别
agesex_E <- lm(y ~ AE)  # 表观
# ---- 7. HMB 阈值：在 Early OOF PMBS 上 Youden，冻结 -------------------------------
E[, `:=`(PMBS = oof_pmbs, PMBS_apparent = PMBS_E_app, pred_oof = oof_pred)]
E[, HMB := as.integer(MBS >= 3)]
roc_E <- roc(E$HMB, E$PMBS, levels = c(0, 1), direction = "<", quiet = TRUE)
yo <- coords(roc_E, "best", ret = c("threshold", "sensitivity", "specificity"), best.method = "youden", transpose = FALSE)
cutoff <- as.numeric(yo$threshold[1])
auc_E <- as.numeric(auc(roc_E)); ci_E <- as.numeric(ci.auc(roc_E))
# ---- 8. Late：冻结模型 ----------------------------------------------------------
XL <- cbind(ZL[, stable], AL)
L[, PMBS := pm(ZL)]
L[, pred := b0 + as.numeric(XL[, c(stable, "Age_z", "Male")] %*% c(bp, b_age, b_male))]
L[, HMB := as.integer(MBS >= 3)]
roc_L <- roc(L$HMB, L$PMBS, levels = c(0, 1), direction = "<", quiet = TRUE)
auc_L <- as.numeric(auc(roc_L)); ci_L <- as.numeric(ci.auc(roc_L))
sens <- function(D) c(sens = mean(D$PMBS[D$HMB == 1] >= cutoff), spec = mean(D$PMBS[D$HMB == 0] < cutoff))
sE <- sens(E); sL <- sens(L)
cal <- lm(MBS ~ pred, data = L); cc <- confint(cal)
# 年龄+性别基线（Early 拟合 → Late 评估）
b_as <- coef(lm(MBS ~ Age + Sex, data = E)); L[, pred_agesex := b_as[1] + b_as[2] * Age + b_as[3] * Sex]
perf <- rbind(cbind(cohort = "Derivation (10-fold OOF)", model = "PMBS + age + sex", metrics(E$MBS, E$pred_oof)),
              cbind(cohort = "Derivation (apparent)", model = "PMBS + age + sex", metrics(E$MBS, pred_E_app)),
              cbind(cohort = "Validation (frozen)", model = "PMBS + age + sex", metrics(L$MBS, L$pred)),
              cbind(cohort = "Validation (frozen)", model = "age + sex only", metrics(L$MBS, L$pred_agesex)))
perf[, `:=`(cor_PMBS_only = c(cor(E$MBS, E$PMBS), cor(E$MBS, PMBS_E_app), cor(L$MBS, L$PMBS), NA))]
fwrite(perf, file.path(TAB, "S04_PMBS_performance.csv"))
cls <- data.table(cohort = c("Derivation (OOF PMBS)", "Validation (frozen)"), AUROC = c(auc_E, auc_L),
                  CI_lower = c(ci_E[1], ci_L[1]), CI_upper = c(ci_E[3], ci_L[3]), cutoff = cutoff,
                  sensitivity = c(sE["sens"], sL["sens"]), specificity = c(sE["spec"], sL["spec"]),
                  calib_intercept = c(NA, coef(cal)[1]), calib_slope = c(NA, coef(cal)[2]))
fwrite(cls, file.path(TAB, "S04_PMBS_HMB_discrimination.csv"))
coef_dt <- merge(data.table(protein = stable, coefficient = bp), stab[, .(protein, selection_count, selection_frequency)], by = "protein")
setorder(coef_dt, -coefficient); coef_dt <- coef_dt[order(-abs(coefficient))]
fwrite(coef_dt, file.path(TAB, "S04_PMBS_protein_coefficients.csv"))
fwrite(data.table(lambda_min = lam, intercept = b0, beta_age_z = b_age, beta_male = b_male, age_mean = age_m, age_sd = age_s,
                  HMB_cutoff = cutoff, early_PMBS_median = median(E$PMBS), early_PMBS_mean = mean(E$PMBS),
                  early_PMBS_sd = sd(E$PMBS), n_stable = length(stable)), file.path(TAB, "S04_PMBS_model_parameters.csv"))
# 个体水平评分（含 ROC 曲线数据）
sc <- rbind(E[, .(f.eid, split, MBS, PMBS, pred = pred_oof)], L[, .(f.eid, split, MBS, PMBS, pred)])
fwrite(sc, file.path(DATA, "PMBS_scores.csv.gz"))
fwrite(data.table(sens = roc_E$sensitivities, spec = roc_E$specificities, cohort = "Derivation"), file.path(DATA, "roc_E.csv"))
fwrite(data.table(sens = roc_L$sensitivities, spec = roc_L$specificities, cohort = "Validation"), file.path(DATA, "roc_L.csv"))
fwrite(dat[, c("f.eid", "split")], file.path(DATA, "proteomic_split.csv"))
# 与原模型的蛋白重叠（原系数表缺失时跳过）
if (!is.null(ORIG_COEF)) {
  orig <- fread(ORIG_COEF)
  log_msg("overlap with original 78 proteins: ", length(intersect(stable, orig$protein)), " of ", length(stable))
} else {
  log_msg("original PMBS coefficient file not found; overlap check skipped")
}
print(perf); print(cls)
log_msg("done in ", round(difftime(Sys.time(), t0, units = "mins"), 1), " min")
})
log_msg("step 04_proteomics.R done in ", round(as.numeric(difftime(Sys.time(), t_step, units = "mins")), 1), " min")

# ============================================================================
# STEP 06  05_incremental.R  (C-index and delta C across 550 endpoints)
# ============================================================================
Sys.setenv(STEP = "05_incremental")
t_step <- Sys.time()
local({
# 05_incremental.R —— PMBS 的增量预测价值（Early 拟合 → 冻结 → Late 评估）
source(HELPER)
library(parallel)
t0 <- Sys.time()
N_BOOT <- 1000L; MIN_EV <- 50L

coh <- fread(file.path(DATA, "cohort.csv.gz"), colClasses = list(character = "f.eid"))
sc <- fread(file.path(DATA, "PMBS_scores.csv.gz"), colClasses = list(character = "f.eid"))
par <- fread(file.path(TAB, "S04_PMBS_model_parameters.csv"))
pc <- fread(file.path(DATA, "phecode_cases_incident100.csv"), colClasses = list(character = "phecode"))
dx_first <- fread(file.path(DATA, "dx_first.csv"), colClasses = list(character = c("f.eid", "phecode")))
dx_first[, first_date := as.IDate(first_date)]; setkey(dx_first, phecode)
ex_long <- fread(file.path(DATA, "phecode_exclude_long.csv"), colClasses = "character"); setkey(ex_long, target_phecode)

# 连续常规指标（增强常规模型 B2）：缺失用 Early 均值填补
coh[, `:=`(logTG = log(Triglycerides), SBP = sbp)]
CONT <- c("BMI", "WC", "logTG", "HDL", "Glucose", "Glycated_hemoglobin", "SBP")
early_ids <- sc[split == "Early", f.eid]
for (v in CONT) { m <- mean(coh[f.eid %chin% early_ids][[v]], na.rm = TRUE); coh[is.na(get(v)), (v) := m] }
base <- prep_base(coh, sc)
base[, PMBS_z := (PMBS - par$early_PMBS_mean) / par$early_PMBS_sd]
base[, split := factor(split)]
keep5 <- intersect(names(base), c("f.eid", "death_date", "censor_date", "landmark", "Sex", "MBS", "MBS_group", "split", "PMBS_z", COVARS, CONT))
base <- base[, ..keep5]
bE <- base[split == "Early"]; bL <- base[split == "Late"]
log_msg("landmark cohorts: Early=", nrow(bE), " Late=", nrow(bL))

cidx <- function(t, e, s) tryCatch(suppressWarnings(concordance(Surv(t, e) ~ s, reverse = TRUE)$concordance), error = function(e) NA_real_)
run_one <- function(i) {
  p <- pc$phecode[i]; p_sex <- pc$outcome_sex[i]
  re <- build_riskset(bE, p, p_sex, dx_first, ex_long); de <- re$d; covs <- re$covs
  if (sum(de$event) < MIN_EV) return(data.table(phecode = p, eligible = FALSE, reason = "derivation_events<50"))
  rl <- build_riskset(bL, p, p_sex, dx_first, ex_long); dl <- rl$d
  if (sum(dl$event) < MIN_EV) return(data.table(phecode = p, eligible = FALSE, reason = "validation_events<50"))
  for (v in intersect(covs, FACTOR_VARS)) { lv <- levels(de[[v]]); dl[[v]] <- factor(as.character(dl[[v]]), levels = lv) }
  dl <- dl[complete.cases(dl[, c(covs, "MBS", "PMBS_z", CONT), with = FALSE])]
  fm <- function(rhs) as.formula(paste("Surv(fu, event) ~", paste(c(rhs, covs), collapse = " + ")))
  rhsB2 <- c("MBS", CONT)
  mods <- list(A = character(0), B = "MBS", B2 = rhsB2, C = c("MBS", "PMBS_z"), C2 = c(rhsB2, "PMBS_z"))
  fits <- lapply(mods, function(r) tryCatch(coxph(fm(r), data = de, ties = "efron"), error = function(e) NULL))
  if (any(sapply(fits, is.null))) return(data.table(phecode = p, eligible = FALSE, reason = "model_failed"))
  lp <- lapply(fits, function(f) as.numeric(predict(f, newdata = dl, type = "lp")))
  if (any(sapply(lp, function(x) anyNA(x)))) return(data.table(phecode = p, eligible = FALSE, reason = "prediction_NA"))
  cp <- sapply(lp, function(s) cidx(dl$fu, dl$event, s))
  set.seed(SEED + i)
  bt <- replicate(N_BOOT, {
    ix <- sample.int(nrow(dl), replace = TRUE)
    sapply(lp[c("B", "C", "B2", "C2")], function(s) cidx(dl$fu[ix], dl$event[ix], s[ix]))
  })
  q <- function(x) quantile(x, c(.025, .975), na.rm = TRUE)
  d1 <- bt["C", ] - bt["B", ]; d2 <- bt["C2", ] - bt["B2", ]
  # Late 中重拟合：PMBS 的似然比检验（调整 MBS / 调整 MBS+连续指标）
  fB <- coxph(fm("MBS"), dl); fC <- coxph(fm(c("MBS", "PMBS_z")), dl)
  fB2 <- coxph(fm(rhsB2), dl); fC2 <- coxph(fm(c(rhsB2, "PMBS_z")), dl)
  hr <- summary(fC)$conf.int["PMBS_z", ]; hr2 <- summary(fC2)$conf.int["PMBS_z", ]
  data.table(phecode = p, eligible = TRUE, reason = "eligible", n_early = nrow(de), events_early = sum(de$event),
             n_late = nrow(dl), events_late = sum(dl$event),
             C_A = cp["A"], C_B = cp["B"], C_B2 = cp["B2"], C_C = cp["C"], C_C2 = cp["C2"],
             dC_CB = cp["C"] - cp["B"], dC_CB_lo = q(d1)[1], dC_CB_hi = q(d1)[2],
             dC_C2B2 = cp["C2"] - cp["B2"], dC_C2B2_lo = q(d2)[1], dC_C2B2_hi = q(d2)[2],
             dC_BA = cp["B"] - cp["A"],
             HR_PMBS_adjMBS = hr["exp(coef)"], HR_lo = hr["lower .95"], HR_hi = hr["upper .95"],
             p_LRT_PMBS = anova(fB, fC)[2, "Pr(>|Chi|)"],
             HR_PMBS_adjMBS_cont = hr2["exp(coef)"], p_LRT_PMBS_cont = anova(fB2, fC2)[2, "Pr(>|Chi|)"])
}
cl <- makeCluster(N_CORES)
cluster_export(cl, c("bE", "bL", "pc", "dx_first", "ex_long", "COVARS", "FACTOR_VARS", "CONT", "SEED", "N_BOOT", "MIN_EV",
                    "build_riskset", "cidx", "run_one"))
clusterEvalQ(cl, { library(data.table); library(survival) })
res <- parLapplyLB(cl, order(-pc$cox_cases), run_one)
stopCluster(cl)
all <- rbindlist(res, fill = TRUE)
all <- merge(pc[, .(phecode, description, group, outcome_sex)], all, by = "phecode")
el <- all[eligible == TRUE]
el[, `:=`(FDR_LRT = p.adjust(p_LRT_PMBS, "BH"), FDR_LRT_cont = p.adjust(p_LRT_PMBS_cont, "BH"))]
el[, improved := dC_CB_lo > 0 & FDR_LRT < 0.05]
el[, improved_vs_enhanced := dC_C2B2_lo > 0 & FDR_LRT_cont < 0.05]
fwrite(all[eligible == FALSE], file.path(TAB, "S05_incremental_ineligible.csv"))
fwrite(el[order(-dC_CB)], file.path(TAB, "S05_incremental_Cindex_all_endpoints.csv"))
sm <- data.table(eligible = nrow(el), median_dC_CB = median(el$dC_CB), mean_dC_CB = mean(el$dC_CB),
                 n_dC_positive = sum(el$dC_CB > 0), n_CI_above0 = sum(el$dC_CB_lo > 0), n_FDR_sig = sum(el$FDR_LRT < 0.05),
                 n_improved = sum(el$improved), median_dC_improved = median(el[improved == TRUE, dC_CB]),
                 median_dC_C2B2 = median(el$dC_C2B2), n_CI_above0_enh = sum(el$dC_C2B2_lo > 0), n_FDR_sig_enh = sum(el$FDR_LRT_cont < 0.05),
                 n_improved_enh = sum(el$improved_vs_enhanced), median_dC_improved_enh = median(el[improved_vs_enhanced == TRUE, dC_C2B2]),
                 median_C_A = median(el$C_A), median_C_B = median(el$C_B), median_C_B2 = median(el$C_B2), median_C_C = median(el$C_C), median_C_C2 = median(el$C_C2))
fwrite(sm, file.path(TAB, "S05_incremental_summary.csv"))
print(t(sm))
log_msg("eligible=", nrow(el), "; improved vs MBS model=", sm$n_improved, "; vs enhanced model=", sm$n_improved_enh)
log_msg("done in ", round(difftime(Sys.time(), t0, units = "mins"), 1), " min")
})
log_msg("step 05_incremental.R done in ", round(as.numeric(difftime(Sys.time(), t_step, units = "mins")), 1), " min")

# ============================================================================
# STEP 07  06_joint.R  (joint MBS x PMBS strata)
# ============================================================================
Sys.setenv(STEP = "06_joint")
t_step <- Sys.time()
local({
# 06_joint.R —— MBS × PMBS 联合分层（Late 队列）。主模型：联合分组 + 协变量（不再另做调整 MBS 的模型）
source(HELPER)
library(parallel)
t0 <- Sys.time(); MIN_GRP <- 50L

coh <- fread(file.path(DATA, "cohort.csv.gz"), colClasses = list(character = "f.eid"))
sc <- fread(file.path(DATA, "PMBS_scores.csv.gz"), colClasses = list(character = "f.eid"))
par <- fread(file.path(TAB, "S04_PMBS_model_parameters.csv"))
pc <- fread(file.path(DATA, "phecode_cases_incident100.csv"), colClasses = list(character = "phecode"))
dx_first <- fread(file.path(DATA, "dx_first.csv"), colClasses = list(character = c("f.eid", "phecode")))
dx_first[, first_date := as.IDate(first_date)]; setkey(dx_first, phecode)
ex_long <- fread(file.path(DATA, "phecode_exclude_long.csv"), colClasses = "character"); setkey(ex_long, target_phecode)

base <- prep_base(coh, sc)
med <- par$early_PMBS_median
base[, joint := factor(paste(fifelse(MBS <= 2, "MHLMB", "HMB"), fifelse(PMBS < med, "Low", "High"), sep = "_"),
                       levels = c("MHLMB_Low", "MHLMB_High", "HMB_Low", "HMB_High"))]
keep6 <- intersect(names(base), c("f.eid", "death_date", "censor_date", "landmark", "Sex", "MBS", "split", "joint", COVARS))
base <- base[, ..keep6]
bL <- base[split == "Late"]
gc_tab <- bL[, .N, by = joint][order(joint)]
fwrite(gc_tab, file.path(TAB, "S06_joint_group_counts_late_landmark.csv"))
fwrite(bL[, .N, by = .(joint, MBS)][order(joint, MBS)], file.path(TAB, "S06_joint_group_MBS_composition.csv"))
log_msg("Early PMBS median=", med, "; late groups: ", paste(gc_tab$joint, gc_tab$N, collapse = "; "))

cnt <- function(f, term) { s <- summary(f); list(ci = s$conf.int, co = s$coefficients) }
run_one <- function(i) {
  p <- pc$phecode[i]; p_sex <- pc$outcome_sex[i]
  r <- build_riskset(bL, p, p_sex, dx_first, ex_long); d <- r$d; covs <- r$covs
  d <- d[complete.cases(d[, c(covs, "MBS", "joint"), with = FALSE])]
  ev <- d[, .(n = .N, ev = sum(event)), by = joint]
  evv <- setNames(ev$ev, as.character(ev$joint))
  g <- function(k) if (k %in% names(evv)) evv[[k]] else 0L
  info <- data.table(phecode = p, N = nrow(d), events = sum(d$event),
                     ev_ref = g("MHLMB_Low"), ev_MHLMB_High = g("MHLMB_High"), ev_HMB_Low = g("HMB_Low"), ev_HMB_High = g("HMB_High"))
  if (min(info$ev_ref, info$ev_MHLMB_High, info$ev_HMB_Low, info$ev_HMB_High) < MIN_GRP) return(list(info = cbind(info, eligible = FALSE), main = NULL, contr = NULL))
  d[, joint := droplevels(joint)]
  fm <- function(rhs) as.formula(paste("Surv(fu, event) ~", paste(c(rhs, covs), collapse = " + ")))
  out <- list(); contr <- list()
  for (mod in "joint_model") {
    rhs <- "joint"
    f <- tryCatch(coxph(fm(rhs), data = d), error = function(e) NULL)
    if (is.null(f)) next
    s <- summary(f); nm <- c("jointMHLMB_High", "jointHMB_Low", "jointHMB_High")
    if (!all(nm %in% rownames(s$conf.int))) next
    out[[mod]] <- data.table(model = mod, phecode = p, comparison = c("MHLMB_High vs ref", "HMB_Low vs ref", "HMB_High vs ref"),
                             HR = s$conf.int[nm, "exp(coef)"], lo = s$conf.int[nm, "lower .95"], hi = s$conf.int[nm, "upper .95"],
                             p_value = s$coefficients[nm, "Pr(>|z|)"])
    b <- coef(f); V <- vcov(f)
    cf <- function(a, b2, lab) { dlt <- b[a] - b[b2]; se <- sqrt(V[a, a] + V[b2, b2] - 2 * V[a, b2])
      data.table(model = mod, phecode = p, comparison = lab, HR = exp(dlt), lo = exp(dlt - 1.96 * se), hi = exp(dlt + 1.96 * se),
                 p_value = 2 * pnorm(-abs(dlt / se))) }
    contr[[mod]] <- rbind(cf("jointHMB_High", "jointHMB_Low", "HMB_High vs HMB_Low (PMBS within HMB)"),
                          cf("jointHMB_High", "jointMHLMB_High", "HMB_High vs MHLMB_High (MBS within high PMBS)"))
  }
  list(info = cbind(info, eligible = TRUE), main = rbindlist(out), contr = rbindlist(contr))
}
cl <- makeCluster(N_CORES)
cluster_export(cl, c("bL", "pc", "dx_first", "ex_long", "COVARS", "FACTOR_VARS", "MIN_GRP", "build_riskset", "run_one"))
clusterEvalQ(cl, { library(data.table); library(survival) })
res <- parLapplyLB(cl, order(-pc$cox_cases), run_one)
stopCluster(cl)
info <- rbindlist(lapply(res, `[[`, "info"), fill = TRUE)
main <- rbindlist(lapply(res, `[[`, "main"), fill = TRUE); contr <- rbindlist(lapply(res, `[[`, "contr"), fill = TRUE)
meta <- pc[, .(phecode, description, group)]
main <- merge(meta, main, by = "phecode"); contr <- merge(meta, contr, by = "phecode")
main[, FDR := p.adjust(p_value, "BH"), by = .(model, comparison)]
contr[, FDR := p.adjust(p_value, "BH"), by = .(model, comparison)]
fwrite(merge(meta, info, by = "phecode"), file.path(TAB, "S06_joint_eligibility.csv"))
fwrite(main, file.path(TAB, "S06_joint_main.csv")); fwrite(contr, file.path(TAB, "S06_joint_pairwise_contrasts.csv"))
smy <- rbind(main[, .(tested = .N, sig = sum(FDR < 0.05), up = sum(FDR < 0.05 & HR > 1), down = sum(FDR < 0.05 & HR < 1)), by = .(model, comparison)],
             contr[, .(tested = .N, sig = sum(FDR < 0.05), up = sum(FDR < 0.05 & HR > 1), down = sum(FDR < 0.05 & HR < 1)), by = .(model, comparison)])
fwrite(smy, file.path(TAB, "S06_joint_summary.csv")); print(smy)
log_msg("eligible diseases: ", sum(info$eligible))
log_msg("done in ", round(difftime(Sys.time(), t0, units = "mins"), 1), " min")
})
log_msg("step 06_joint.R done in ", round(as.numeric(difftime(Sys.time(), t_step, units = "mins")), 1), " min")

# ============================================================================
# STEP 08  07_tables_figures.R  (Table 1 and Table S4 source tables)
# ============================================================================
Sys.setenv(STEP = "07_tables_figures")
t_step <- Sys.time()
local({
# 07_tables_figures.R —— Table 1、Table S4（SMD）、Figure 1–4、Figure S1
suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(tableone); library(smd); library(flextable); library(officer) })

coh <- fread(file.path(DATA, "cohort.csv.gz"), colClasses = list(character = "f.eid"))
sp <- fread(file.path(DATA, "proteomic_split.csv"), colClasses = list(character = "f.eid"))

# ---- 变量标签 --------------------------------------------------------------------
prep <- function(D) {
  D <- copy(D)
  D[, `:=`(Sex_f = factor(Sex, 0:1, c("Female", "Male")),
           Ethnic = factor(White_race, c(1, 0, 2), c("White", "Non-white", "Unknown")),
           Smoking = factor(Smoking_status, 0:3, c("Never", "Previous", "Current", "Unknown")),
           Alcohol = factor(Alcohol_intake_frequency2, 0:3, c("Special occasions or never", "Often", "Daily or almost daily", "Unknown")),
           Activity = factor(Ipaq_activity_group, 0:3, c("Low", "Moderate", "High", "Unknown")),
           Educ = factor(Education, 1:8, c("College or University degree", "A levels/AS levels or equivalent", "O levels/GCSEs or equivalent",
                                           "CSEs or equivalent", "NVQ or HND or HNC or equivalent", "Other professional qualifications",
                                           "None of the above", "Unknown")))]
  D
}
vars <- c("Age", "Sex_f", "Ethnic", "BMI", "WC", "sbp", "dbp", "Glucose", "Triglycerides", "HDL", "Smoking", "Alcohol",
          "Activity", "Educ", "Townsend_deprivation_index")
catv <- c("Sex_f", "Ethnic", "Smoking", "Alcohol", "Activity", "Educ")
tidy_t1 <- function(t) { m <- print(t, showAllLevels = TRUE, printToggle = FALSE, noSpaces = TRUE, smd = FALSE, test = TRUE, quote = FALSE)
  data.table(Characteristic = rownames(m), m) }
to_docx <- function(dt, file, title) {
  ft <- flextable(dt) |> fontsize(size = 8, part = "all") |> font(fontname = "Times New Roman", part = "all") |> autofit()
  d <- read_docx() |> body_add_par(title, style = "heading 1") |> body_add_flextable(ft); print(d, target = file)
}

relab <- function(T) {
  mp <- c("Age (mean (SD))" = "Age, years, mean (SD)", "Sex_f (%)" = "Sex, n (%)", "Ethnic (%)" = "Ethnic background, n (%)",
          "BMI (mean (SD))" = "BMI, kg/m², mean (SD)", "WC (mean (SD))" = "Waist circumference, cm, mean (SD)",
          "sbp (mean (SD))" = "Systolic blood pressure, mmHg, mean (SD)", "dbp (mean (SD))" = "Diastolic blood pressure, mmHg, mean (SD)",
          "Glucose (mean (SD))" = "Glucose, mmol/L, mean (SD)", "Triglycerides (mean (SD))" = "Triglycerides, mmol/L, mean (SD)",
          "HDL (mean (SD))" = "HDL cholesterol, mmol/L, mean (SD)", "Smoking (%)" = "Smoking status, n (%)",
          "Alcohol (%)" = "Alcohol intake frequency, n (%)", "Activity (%)" = "Physical activity, n (%)", "Educ (%)" = "Education, n (%)",
          "Townsend_deprivation_index (mean (SD))" = "Townsend deprivation index, mean (SD)", "MBS_f (%)" = "MBS score, n (%)",
          "MBS_group (%)" = "MBS group, n (%)")
  i <- T$Characteristic %in% names(mp); T$Characteristic[i] <- mp[T$Characteristic[i]]
  setnames(T, "level", "Category"); T[is.na(Category) | Category == "NA", Category := ""]; T
}
D <- prep(coh); D[, MBS_group := factor(MBS_group, c("MH", "LMB", "HMB"))]
t1 <- CreateTableOne(vars, strata = "MBS_group", data = D, factorVars = catv, addOverall = TRUE, test = TRUE)
T1 <- relab(tidy_t1(t1)); fwrite(T1, file.path(TAB, "Table1_baseline_by_MBS_group.csv"))
to_docx(T1, file.path(TAB, "Table1_baseline_by_MBS_group.docx"), paste0("Table 1. Baseline characteristics by MBS group (n = ", format(nrow(D), big.mark = ","), ")"))

P <- merge(D, sp, by = "f.eid"); P[, split := factor(split, c("Early", "Late"))]
P[, MBS_f := factor(MBS)]
t4 <- CreateTableOne(c(vars, "MBS_f", "MBS_group"), strata = "split", data = P, factorVars = c(catv, "MBS_f", "MBS_group"), test = TRUE)
m4 <- print(t4, showAllLevels = TRUE, printToggle = FALSE, noSpaces = TRUE, smd = TRUE, test = TRUE, quote = FALSE)
T4 <- relab(data.table(Characteristic = rownames(m4), m4))
fwrite(T4, file.path(TAB, "TableS4_derivation_vs_validation.csv"))
to_docx(T4, file.path(TAB, "TableS4_derivation_vs_validation.docx"), "Table S4. Derivation (Early) vs validation (Late) cohorts")

# ---- 共用绘图 --------------------------------------------------------------------
sys_cols <- c("circulatory system" = "#E64B35", "dermatologic" = "#4DBBD5", "digestive" = "#00A087", "endocrine/metabolic" = "#3C5488",
              "genitourinary" = "#F39B7F", "hematopoietic" = "#8491B4", "infectious diseases" = "#91D1C2", "mental disorders" = "#DC0000",
              "musculoskeletal" = "#7E6148", "neoplasms" = "#B09C85", "neurological" = "#6A3D9A", "respiratory" = "#FF7F00", "sense organs" = "#999999")
theme_f <- theme_classic(base_size = 9) + theme(legend.position = "bottom", axis.text.y = element_text(size = 7))
forest_plot <- function(d, ylab_col = "label", title = NULL, xlim = NULL, ptsize = 1.6) {
  d <- copy(d); d[, lab := factor(get(ylab_col), levels = rev(unique(get(ylab_col))))]
  ggplot(d, aes(HR, lab, colour = group)) + geom_vline(xintercept = 1, linetype = 2, colour = "grey40") +
    geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.4) + geom_point(size = ptsize) +
    scale_x_log10() + scale_colour_manual(values = sys_cols, name = NULL) + labs(x = "Hazard ratio (95% CI)", y = NULL, title = title) +
    theme_f + guides(colour = guide_legend(nrow = 3))
}
shorten <- function(x) ifelse(nchar(x) > 42, paste0(substr(x, 1, 40), "…"), x)
topk <- function(d, rank_col, k = 10, decreasing_rank = FALSE) {
  d[order(group, if (decreasing_rank) -get(rank_col) else get(rank_col)), head(.SD, k), by = group]
}

# ---- Figure 1：PheWAS 森林图 ---------------------------------------------------------
ph <- fread(file.path(TAB, "S03_phewas_all_models.csv"), colClasses = list(character = "phecode"))
toplevel <- function(d) d[!grepl("[.]", phecode)]
fc <- toplevel(ph[model == "continuous" & FDR < 0.05]); fc[, `:=`(lo = lower95, hi = upper95, label = shorten(description))]
fh <- toplevel(ph[model == "group" & term == "MBS_groupHMB" & FDR < 0.05]); fh[, `:=`(lo = lower95, hi = upper95, label = shorten(description))]
f1a <- topk(fc, "FDR", 10)[order(-HR)]; f1b <- topk(fh, "FDR", 10)[order(-HR)]
fwrite(f1a, file.path(TAB, "Fig1_data_continuous.csv")); fwrite(f1b, file.path(TAB, "Fig1_data_HMBvsMH.csv"))
g1 <- (forest_plot(f1a, title = "Per 1-point increase in MBS") | forest_plot(f1b, title = "HMB vs MH")) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
ggsave(file.path(FIG, "Figure1_PheWAS_forest.pdf"), g1, width = 11, height = 15); ggsave(file.path(FIG, "Figure1_PheWAS_forest.png"), g1, width = 11, height = 15, dpi = 200)

# ---- Figure 2：PMBS 构建与验证 -------------------------------------------------------
co <- fread(file.path(TAB, "S04_PMBS_protein_coefficients.csv"))
cc <- rbind(co[order(-coefficient)][1:10], co[order(coefficient)][1:10]); cc[, protein := factor(protein, levels = rev(cc$protein))]
pa <- ggplot(cc, aes(coefficient, protein, fill = coefficient > 0)) + geom_col() + geom_vline(xintercept = 0) +
  scale_fill_manual(values = c("TRUE" = "#E64B35", "FALSE" = "#3C8DDE"), guide = "none") + labs(x = "Ridge coefficient", y = NULL) + theme_classic(base_size = 9)
scs <- fread(file.path(DATA, "PMBS_scores.csv.gz"))
perf <- fread(file.path(TAB, "S04_PMBS_performance.csv")); cls <- fread(file.path(TAB, "S04_PMBS_HMB_discrimination.csv"))
scat <- function(D, pr, ttl) {
  ann <- sprintf("r = %.3f\nR² = %.3f\nRMSE = %.3f\nMAE = %.3f", pr$Pearson_r, pr$R2, pr$RMSE, pr$MAE)
  ggplot(D, aes(MBS, pred)) + geom_jitter(width = 0.2, alpha = 0.12, size = 0.5, colour = "#2B3A8F") + geom_smooth(method = "lm", colour = "red", se = FALSE) +
    annotate("text", x = 5.4, y = -0.5, label = ann, hjust = 1, size = 3) + labs(x = "MBS", y = "PMBS-predicted MBS", title = ttl) + theme_classic(base_size = 9)
}
pb <- scat(scs[split == "Early"], perf[cohort == "Derivation (10-fold OOF)" & model == "PMBS + age + sex"], "Derivation (10-fold OOF)")
pcc <- scat(scs[split == "Late"], perf[cohort == "Validation (frozen)" & model == "PMBS + age + sex"], "Validation (frozen model)")
rE <- fread(file.path(DATA, "roc_E.csv")); rL <- fread(file.path(DATA, "roc_L.csv")); rr <- rbind(rE, rL)
pd <- ggplot(rr, aes(1 - spec, sens, colour = cohort)) + geom_line(linewidth = 0.8) + geom_abline(linetype = 2, colour = "grey50") +
  scale_colour_manual(values = c(Derivation = "#D55E00", Validation = "#0072B2"), name = NULL) +
  annotate("text", x = 0.98, y = 0.3, hjust = 1, size = 3, label = sprintf("AUROC derivation (OOF) %.3f\nAUROC validation %.3f\nCutoff %.3f: sens/spec %.2f/%.2f (D), %.2f/%.2f (V)",
           cls$AUROC[1], cls$AUROC[2], cls$cutoff[1], cls$sensitivity[1], cls$specificity[1], cls$sensitivity[2], cls$specificity[2])) +
  labs(x = "1 - Specificity", y = "Sensitivity") + theme_classic(base_size = 9) + theme(legend.position = "top")
g2 <- (pa | pb) / (pcc | pd) + plot_annotation(tag_levels = "A")
ggsave(file.path(FIG, "Figure2_PMBS.pdf"), g2, width = 10, height = 8); ggsave(file.path(FIG, "Figure2_PMBS.png"), g2, width = 10, height = 8, dpi = 200)

# ---- Figure 3：增量预测 ------------------------------------------------------------
inc <- fread(file.path(TAB, "S05_incremental_Cindex_all_endpoints.csv"), colClasses = list(character = "phecode"))
imp <- inc[improved == TRUE][order(group, -dC_CB)]
imp[, label := factor(shorten(description), levels = rev(unique(shorten(description))))]
long <- rbind(imp[, .(label, group, comp = "vs. covariates + MBS", d = dC_CB, lo = dC_CB_lo, hi = dC_CB_hi)],
              imp[, .(label, group, comp = "vs. covariates + MBS + continuous measures", d = dC_C2B2, lo = dC_C2B2_lo, hi = dC_C2B2_hi)])
g3 <- ggplot(long, aes(d, label, colour = group, shape = comp)) + geom_vline(xintercept = 0, linetype = 2) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.3, position = position_dodge(0.6)) + geom_point(position = position_dodge(0.6), size = 1.5) +
  scale_colour_manual(values = sys_cols, name = NULL) + scale_shape_manual(values = c(16, 18), name = NULL) +
  labs(x = "ΔC-index from adding PMBS (95% bootstrap CI)", y = NULL) + theme_f + guides(colour = guide_legend(nrow = 3), shape = guide_legend(nrow = 2))
h <- max(6, 0.17 * nrow(imp) + 3)
ggsave(file.path(FIG, "Figure3_incremental_Cindex.pdf"), g3, width = 9, height = h, limitsize = FALSE)
ggsave(file.path(FIG, "Figure3_incremental_Cindex.png"), g3, width = 9, height = h, dpi = 200, limitsize = FALSE)

# ---- Figure 4：联合分层 ------------------------------------------------------------
jm <- fread(file.path(TAB, "S06_joint_main.csv"), colClasses = list(character = "phecode"))
jm[, label := shorten(description)]
sel <- jm[comparison == "HMB_High vs ref" & FDR < 0.05]
sel <- sel[order(group, -HR), head(.SD, 10), by = group][order(group, -HR)]
pan <- function(cmp, ttl) {
  d <- jm[comparison == cmp & phecode %in% sel$phecode]; d <- d[match(sel$phecode, d$phecode)]
  d[, label := factor(label, levels = rev(sel$label))]; d[, sig := FDR < 0.05]
  ggplot(d, aes(HR, label, colour = group, alpha = sig)) + geom_vline(xintercept = 1, linetype = 2, colour = "grey40") +
    geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.4) + geom_point(size = 1.8) +
    scale_alpha_manual(values = c("TRUE" = 1, "FALSE" = 0.35), guide = "none") + scale_x_log10() +
    scale_colour_manual(values = sys_cols, name = NULL) + labs(x = "HR (95% CI)", y = NULL, title = ttl) + theme_f }
g4 <- (pan("MHLMB_High vs ref", "MH/LMB + high PMBS") | pan("HMB_Low vs ref", "HMB + low PMBS") | pan("HMB_High vs ref", "HMB + high PMBS")) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
hh <- max(6, 0.2 * nrow(sel) + 3)
ggsave(file.path(FIG, "Figure4_joint.pdf"), g4, width = 13, height = hh); ggsave(file.path(FIG, "Figure4_joint.png"), g4, width = 13, height = hh, dpi = 200)
fwrite(sel, file.path(TAB, "Fig4_selected_endpoints.csv"))

# ---- Figure S1：流程图（文本框）-------------------------------------------------------
f1 <- fread(file.path(TAB, "S01_flow.csv")); f4 <- fread(file.path(TAB, "S04_proteomic_flow.csv"))
fb <- function(lbl, x, y) data.table(lbl = lbl, x = x, y = y)
bx <- rbind(fb(sprintf("UK Biobank\nn = %s", format(f1$n[1], big.mark = ",")), 1, 5),
            fb(sprintf("Excluded: incomplete MBS components\nn = %s", format(f1$n[2], big.mark = ",")), 2.1, 4),
            fb(sprintf("PheWAS cohort\nn = %s", format(f1$n[3], big.mark = ",")), 1, 3),
            fb(sprintf("Olink proteomics available\nn = %s", format(f4$n[1], big.mark = ",")), 4, 5),
            fb(sprintf("Excluded: >20%% missing proteins\nn = %s", format(f4$n[2], big.mark = ",")), 5.1, 4.2),
            fb(sprintf("After QC; with complete MBS\nn = %s", format(f4$n[5], big.mark = ",")), 4, 3.4),
            fb(sprintf("Derivation\nn = %s", format(f4$n[6], big.mark = ",")), 3.3, 2),
            fb(sprintf("Validation\nn = %s", format(f4$n[7], big.mark = ",")), 4.7, 2))
gs <- ggplot(bx, aes(x, y, label = lbl)) + geom_label(size = 3, label.padding = unit(0.4, "lines")) + xlim(0, 6.3) + ylim(1.4, 5.5) + theme_void() +
  annotate("segment", x = 1, xend = 1, y = 4.7, yend = 3.3, arrow = arrow(length = unit(2, "mm"))) +
  annotate("segment", x = 4, xend = 4, y = 4.7, yend = 3.8, arrow = arrow(length = unit(2, "mm"))) +
  annotate("segment", x = 4, xend = 3.3, y = 3.0, yend = 2.4, arrow = arrow(length = unit(2, "mm"))) +
  annotate("segment", x = 4, xend = 4.7, y = 3.0, yend = 2.4, arrow = arrow(length = unit(2, "mm")))
ggsave(file.path(FIG, "FigureS1_flow.png"), gs, width = 9, height = 5, dpi = 200); ggsave(file.path(FIG, "FigureS1_flow.pdf"), gs, width = 9, height = 5)
log_msg("tables and figures done")
})
log_msg("step 07_tables_figures.R done in ", round(as.numeric(difftime(Sys.time(), t_step, units = "mins")), 1), " min")

# ============================================================================
# STEP 09  13_mechanism_components.R  (protein-component associations)
# ============================================================================
Sys.setenv(STEP = "13_mechanism_components")
t_step <- Sys.time()
local({
# 13_mechanism_components.R —— PMBS 机制线索 (1)：蛋白-MBS 成分关联图谱（核心蛋白 vs 成分特异蛋白）
# 推导队列发现，验证队列重复；模型 A：调整协变量；模型 B：另外互相调整其余 4 项成分
library(parallel)
t0 <- Sys.time()
OUT <- file.path(ROOT, "06_mechanism"); dir.create(file.path(OUT, "tables"), recursive = TRUE, showWarnings = FALSE)

# ---- 重建标准化蛋白矩阵（冻结参数）-------------------------------------------------
prm <- fread(file.path(TAB, "S04_frozen_preprocessing_parameters.csv"))
PROT <- prm$protein
pro <- fread(OLINK_FILE); setnames(pro, "eid", "f.eid"); pro[, f.eid := as.character(f.eid)]
sp <- fread(file.path(DATA, "proteomic_split.csv"), colClasses = list(character = "f.eid"))
coh <- fread(file.path(DATA, "cohort.csv.gz"), colClasses = list(character = "f.eid"))
dat <- merge(sp, coh, by = "f.eid"); dat <- merge(dat, pro[, c("f.eid", PROT), with = FALSE], by = "f.eid")
M <- as.matrix(dat[, ..PROT]); na <- is.na(M); M[na] <- rep(prm$imputation_mean, each = nrow(M))[na]
Z <- sweep(sweep(M, 2, prm$scaling_mean), 2, prm$scaling_sd, "/"); colnames(Z) <- PROT
COMP <- c("c1_adip", "c2_gluc_new", "c3_bp", "c4_tg", "c5_hdl_new")
CN <- c("Adiposity", "Dysglycaemia", "Blood pressure", "Triglycerides", "Low HDL")
Y <- sapply(COMP, function(v) as.integer(dat[[v]])); colnames(Y) <- CN
cov_df <- dat[, .(Sex = factor(Sex), Age, White_race = factor(White_race), Smoking_status = factor(Smoking_status),
                  Alcohol = factor(Alcohol_intake_frequency2), Ipaq = factor(Ipaq_activity_group), Education = factor(Education), Townsend = Townsend_deprivation_index)]
Xc <- model.matrix(~ ., cov_df)
log_msg("matrix ", nrow(Z), " x ", ncol(Z), "; component prevalence: ", paste(CN, round(colMeans(Y), 3), collapse = "; "))

one_fit <- function(Xb, y, z) {
  f <- tryCatch(suppressWarnings(glm.fit(cbind(Xb, z), y, family = binomial())), error = function(e) NULL)
  if (is.null(f) || !f$converged) return(c(NA_real_, NA_real_))
  p <- ncol(Xb) + 1; r <- tryCatch(summary.glm(structure(f, class = c("glm", "lm")))$coefficients[p, 1:2], error = function(e) c(NA_real_, NA_real_)); r
}
run_cohort <- function(idx) {
  Zs <- Z[idx, ]; Ys <- Y[idx, ]; Xs <- Xc[idx, ]
  out <- list()
  for (k in seq_along(CN)) {
    others <- setdiff(seq_along(CN), k)
    XA <- Xs; XB <- cbind(Xs, Ys[, others])
    cl <- makeCluster(min(N_CORES, 8L)); cluster_export(cl, c("Zs", "Ys", "XA", "XB", "k", "one_fit"))
    ra <- parLapply(cl, seq_len(ncol(Zs)), function(j) one_fit(XA, Ys[, k], Zs[, j]))
    rb <- parLapply(cl, seq_len(ncol(Zs)), function(j) one_fit(XB, Ys[, k], Zs[, j]))
    stopCluster(cl)
    ra <- do.call(rbind, ra); rb <- do.call(rbind, rb)
    out[[k]] <- data.table(protein = colnames(Zs), component = CN[k], betaA = ra[, 1], seA = ra[, 2], betaB = rb[, 1], seB = rb[, 2])
  }
  rbindlist(out)
}
E <- run_cohort(which(dat$split == "Early")); L <- run_cohort(which(dat$split == "Late"))
tmp <- function(D, s) { D[, `:=`(zA = betaA / seA, zB = betaB / seB)]; D[, `:=`(pA = 2 * pnorm(-abs(zA)), pB = 2 * pnorm(-abs(zB)))]
  D[, `:=`(fdrA = p.adjust(pA, "BH"), fdrB = p.adjust(pB, "BH"))]; setnames(D, setdiff(names(D), c("protein", "component")), paste0(setdiff(names(D), c("protein", "component")), "_", s)); D }
R <- merge(tmp(E, "E"), tmp(L, "L"), by = c("protein", "component"))
R[, replicated_A := fdrA_E < 0.05 & pA_L < 0.05 & sign(betaA_E) == sign(betaA_L)]
R[, replicated_B := fdrB_E < 0.05 & pB_L < 0.05 & sign(betaB_E) == sign(betaB_L)]
fwrite(R, file.path(OUT, "tables", "protein_component_associations_all.csv"))

# ---- 汇总：每个蛋白关联几个成分 ---------------------------------------------------
S <- R[, .(n_comp_A = sum(replicated_A), n_comp_B = sum(replicated_B),
           dirs = paste(unique(sign(betaA_E[replicated_A])), collapse = ","),
           comps_A = paste(component[replicated_A], collapse = "; "), comps_B = paste(component[replicated_B], collapse = "; ")), by = protein]
S[, consistent_dir := !grepl(",", dirs)]
coef <- fread(file.path(TAB, "S04_PMBS_protein_coefficients.csv"))
S <- merge(S, coef[, .(protein, PMBS_coefficient = coefficient)], by = "protein", all.x = TRUE)
S[, in_PMBS := !is.na(PMBS_coefficient)]
S[, class := fifelse(n_comp_A >= 4 & consistent_dir, "core (>=4 components, same direction)",
             fifelse(n_comp_B == 1, "component-specific (1 component after mutual adjustment)",
             fifelse(n_comp_A == 0, "none replicated", "intermediate")))]
fwrite(S, file.path(OUT, "tables", "protein_component_summary.csv"))
tab_all <- S[, .N, by = .(in_PMBS, class)][order(in_PMBS, class)]; print(tab_all)
fwrite(tab_all, file.path(OUT, "tables", "protein_class_counts.csv"))

# ---- 全蛋白组：成分间"蛋白效应向量"相关（共享结构）-----------------------------------
W <- dcast(R, protein ~ component, value.var = "betaA_E")
cm <- cor(W[, ..CN], use = "pairwise.complete.obs"); print(round(cm, 2)); fwrite(as.data.table(cm, keep.rownames = "component"), file.path(OUT, "tables", "component_effect_correlation.csv"))
sig_n <- R[, .(n_sig_E = sum(fdrA_E < 0.05), n_replicated = sum(replicated_A), n_replicated_mutualadj = sum(replicated_B)), by = component]; print(sig_n)
fwrite(sig_n, file.path(OUT, "tables", "component_significant_protein_counts.csv"))
log_msg("PMBS proteins: core=", S[in_PMBS == TRUE & grepl("^core", class), .N], "; specific=", S[in_PMBS == TRUE & grepl("^component-specific", class), .N],
        "; of ", S[in_PMBS == TRUE, .N])
log_msg("done in ", round(difftime(Sys.time(), t0, units = "mins"), 1), " min")
})
log_msg("step 13_mechanism_components.R done in ", round(as.numeric(difftime(Sys.time(), t_step, units = "mins")), 1), " min")

# ============================================================================
# STEP 10  13b_mechanism_axes.R  (seven metabolic axes and Figure 5)
# ============================================================================
Sys.setenv(STEP = "13b_mechanism_axes")
t_step <- Sys.time()
local({
# 13b_mechanism_axes.R —— PMBS 机制线索 (1b)：蛋白对各条"连续代谢轴"的独立（互相调整）关联
# 7 个连续指标同时放入同一模型，得到每个蛋白对每条轴的偏效应（每 SD）；推导队列发现、验证队列重复
suppressPackageStartupMessages({ library(ggplot2) })
OUT <- file.path(ROOT, "06_mechanism"); dir.create(file.path(OUT, "figures"), showWarnings = FALSE); dir.create(file.path(OUT, "tables"), showWarnings = FALSE)
prm <- fread(file.path(TAB, "S04_frozen_preprocessing_parameters.csv")); PROT <- prm$protein
pro <- fread(OLINK_FILE); setnames(pro, "eid", "f.eid"); pro[, f.eid := as.character(f.eid)]
sp <- fread(file.path(DATA, "proteomic_split.csv"), colClasses = list(character = "f.eid"))
coh <- fread(file.path(DATA, "cohort.csv.gz"), colClasses = list(character = "f.eid"))
dat <- merge(sp, coh, by = "f.eid"); dat <- merge(dat, pro[, c("f.eid", PROT), with = FALSE], by = "f.eid")
M <- as.matrix(dat[, ..PROT]); na <- is.na(M); M[na] <- rep(prm$imputation_mean, each = nrow(M))[na]
Z <- sweep(sweep(M, 2, prm$scaling_mean), 2, prm$scaling_sd, "/"); colnames(Z) <- PROT
dat[, `:=`(logTG = log(Triglycerides), SBP = sbp)]
AX <- c("BMI", "WC", "logTG", "HDL", "Glucose", "Glycated_hemoglobin", "SBP"); AXN <- c("BMI", "Waist", "Triglycerides", "HDL (inverse)", "Glucose", "HbA1c", "Systolic BP")
isE <- dat$split == "Early"
for (v in AX) { dat[is.na(get(v)), (v) := mean(dat[isE][[v]], na.rm = TRUE)] }
Sx <- sapply(AX, function(v) (dat[[v]] - mean(dat[isE][[v]])) / sd(dat[isE][[v]])); colnames(Sx) <- AXN
cov_df <- dat[, .(Sex = factor(Sex), Age, White_race = factor(White_race), Smoking_status = factor(Smoking_status), Alcohol = factor(Alcohol_intake_frequency2),
                  Ipaq = factor(Ipaq_activity_group), Education = factor(Education), Townsend = Townsend_deprivation_index)]
Xc <- model.matrix(~ ., cov_df)
fit <- function(idx) {
  X <- cbind(Xc[idx, ], Sx[idx, ]); q <- qr(X); B <- qr.coef(q, Z[idx, ]); Rz <- qr.resid(q, Z[idx, ])
  s2 <- colSums(Rz^2) / (nrow(X) - q$rank); XtXi <- chol2inv(qr.R(q)); se <- sqrt(outer(diag(XtXi), s2))
  ax <- colnames(Sx); list(beta = B[ax, , drop = FALSE], t = (B / se)[ax, , drop = FALSE])
}
fE <- fit(which(isE)); fL <- fit(which(!isE))
long <- rbindlist(lapply(AXN, function(a) data.table(protein = PROT, axis = a, beta_E = fE$beta[a, ], t_E = fE$t[a, ], beta_L = fL$beta[a, ], t_L = fL$t[a, ])))
long[, `:=`(p_E = 2 * pnorm(-abs(t_E)), p_L = 2 * pnorm(-abs(t_L)))]; long[, fdr_E := p.adjust(p_E, "BH")]
long[, replicated := fdr_E < 0.05 & p_L < 0.05 & sign(beta_E) == sign(beta_L)]
# HDL 轴符号翻转为"低 HDL 方向"
long[axis == "HDL (inverse)", `:=`(beta_E = -beta_E, beta_L = -beta_L, t_E = -t_E, t_L = -t_L)]
fwrite(long, file.path(OUT, "tables", "protein_axis_partial_associations.csv"))

coef <- fread(file.path(TAB, "S04_PMBS_protein_coefficients.csv"))
P <- long[protein %in% coef$protein]
dom <- P[order(protein, -abs(t_E))][, .SD[1], by = protein][, .(protein, dominant_axis = axis, dom_beta = beta_E, dom_t = t_E, dom_replicated = replicated)]
n_rep <- P[replicated == TRUE, .(n_axes_replicated = .N), by = protein]
dom <- merge(dom, n_rep, by = "protein", all.x = TRUE); dom[is.na(n_axes_replicated), n_axes_replicated := 0L]
dom <- merge(dom, coef[, .(protein, PMBS_coefficient = coefficient)], by = "protein")
fwrite(dom[order(dominant_axis, -abs(PMBS_coefficient))], file.path(OUT, "tables", "PMBS_protein_dominant_axis.csv"))
print(dom[, .(n = .N, sum_abs_weight = round(sum(abs(PMBS_coefficient)), 3), n_dom_replicated = sum(dom_replicated)), by = dominant_axis][order(-sum_abs_weight)])
# 每条轴上各蛋白组（全蛋白质组）里入选 PMBS 的比例
tab <- long[replicated == TRUE, .(n_replicated = .N, n_in_PMBS = sum(protein %in% coef$protein)), by = axis]; print(tab)
fwrite(tab, file.path(OUT, "tables", "axis_replicated_protein_counts.csv"))
top <- long[replicated == TRUE][order(axis, -abs(t_E))][, head(.SD, 8), by = axis][, .(axis, protein, beta_E = round(beta_E, 3), in_PMBS = protein %in% coef$protein)]
fwrite(top, file.path(OUT, "tables", "axis_top_proteins.csv")); print(top)

# ---- 热图：76 个 PMBS 蛋白 × 7 条轴（推导队列偏效应，每 SD）-----------------------------
W <- dcast(P, protein ~ axis, value.var = "beta_E"); mat <- as.matrix(W[, -1]); rownames(mat) <- W$protein
hc <- hclust(dist(mat), "ward.D2"); ord <- rownames(mat)[hc$order]
H <- melt(as.data.table(mat, keep.rownames = "protein"), id.vars = "protein", variable.name = "axis", value.name = "beta")
H[, protein := factor(protein, levels = rev(ord))]; H <- merge(H, coef[, .(protein, PMBS_coefficient = coefficient)], by = "protein")
H[, sig := paste0(protein, axis) %in% paste0(P[replicated == TRUE]$protein, P[replicated == TRUE]$axis)]
MM <- 1 / 25.4
g1 <- ggplot(H, aes(axis, protein, fill = beta)) + geom_tile() + geom_point(data = H[sig == TRUE], size = 0.35, colour = "black") +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", name = "Standardized β", limits = c(-0.3, 0.3), oob = scales::squish) +
  labs(x = NULL, y = NULL) + theme_classic(base_size = 6, base_family = "Arial") + theme(axis.text.x = element_text(angle = 40, hjust = 1), axis.text.y = element_text(size = 4.5))
g2 <- ggplot(unique(H[, .(protein, PMBS_coefficient)]), aes(PMBS_coefficient, protein, fill = PMBS_coefficient > 0)) + geom_col() + scale_fill_manual(values = c("TRUE" = "#B2182B", "FALSE" = "#2166AC"), guide = "none") +
  labs(x = "Ridge regression coefficient", y = NULL) + theme_classic(base_size = 6, base_family = "Arial") + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
library(patchwork); gg <- (g1 | g2) + plot_layout(widths = c(3, 1))
ggsave(file.path(OUT, "figures", "Fig5_PMBS_axis_heatmap.pdf"), gg, width = 120 * MM, height = 170 * MM, device = cairo_pdf)
ggsave(file.path(OUT, "figures", "Fig5_PMBS_axis_heatmap.png"), gg, width = 120 * MM, height = 170 * MM, dpi = 600)
ggsave(file.path(OUT, "figures", "Fig5_PMBS_axis_heatmap.tif"), gg, width = 120 * MM, height = 170 * MM, dpi = 600, compression = "lzw")
log_msg("done")
})
log_msg("step 13b_mechanism_axes.R done in ", round(as.numeric(difftime(Sys.time(), t_step, units = "mins")), 1), " min")

# ============================================================================
# STEP 11  14_mechanism_attenuation.R  (attenuation and 72-protein sensitivity)
# ============================================================================
Sys.setenv(STEP = "14_mechanism_attenuation")
t_step <- Sys.time()
local({
# 14_mechanism_attenuation.R —— PMBS 机制线索 (2)：
#  (a) 在 MBS–疾病关联中，加入 PMBS 后 MBS 的 HR 被削弱多少（描述性，非因果中介）
source(HELPER)
library(parallel); library(glmnet); library(caret)
t0 <- Sys.time(); set.seed(SEED)
OUT <- file.path(ROOT, "06_mechanism", "tables")

coh <- fread(file.path(DATA, "cohort.csv.gz"), colClasses = list(character = "f.eid"))
sc <- fread(file.path(DATA, "PMBS_scores.csv.gz"), colClasses = list(character = "f.eid"))
par <- fread(file.path(TAB, "S04_PMBS_model_parameters.csv"))
inc <- fread(file.path(TAB, "S05_incremental_Cindex_all_endpoints.csv"), colClasses = list(character = "phecode"))
pc <- fread(file.path(DATA, "phecode_cases_incident100.csv"), colClasses = list(character = "phecode"))[phecode %in% inc$phecode]
dx_first <- fread(file.path(DATA, "dx_first.csv"), colClasses = list(character = c("f.eid", "phecode"))); dx_first[, first_date := as.IDate(first_date)]; setkey(dx_first, phecode)
ex_long <- fread(file.path(DATA, "phecode_exclude_long.csv"), colClasses = "character"); setkey(ex_long, target_phecode)

# ===== (a) 削弱分析：全蛋白质组队列（推导 OOF + 验证冻结 PMBS）=====
base <- prep_base(coh, sc); base[, PMBS_z := (PMBS - par$early_PMBS_mean) / par$early_PMBS_sd]
keep11 <- intersect(names(base), c("f.eid", "death_date", "censor_date", "landmark", "Sex", "MBS", "PMBS_z", COVARS))
base <- base[, ..keep11]
att <- function(i) {
  p <- pc$phecode[i]; r <- build_riskset(base, p, pc$outcome_sex[i], dx_first, ex_long); d <- r$d
  fm <- function(rhs) as.formula(paste("Surv(fu, event) ~", paste(c(rhs, r$covs), collapse = " + ")))
  fB <- tryCatch(coxph(fm("MBS"), d), error = function(e) NULL); fC <- tryCatch(coxph(fm(c("MBS", "PMBS_z")), d), error = function(e) NULL)
  if (is.null(fB) || is.null(fC)) return(NULL)
  bB <- coef(fB)["MBS"]; bC <- coef(fC)["MBS"]
  data.table(phecode = p, n = nrow(d), events = sum(d$event), HR_MBS = exp(bB), HR_MBS_adjPMBS = exp(bC), attenuation = 1 - bC / bB,
             HR_PMBS_perSD_adjMBS = exp(coef(fC)["PMBS_z"]), p_PMBS = summary(fC)$coefficients["PMBS_z", "Pr(>|z|)"])
}
cl <- makeCluster(N_CORES); cluster_export(cl, c("base", "pc", "dx_first", "ex_long", "COVARS", "FACTOR_VARS", "build_riskset", "att"))
clusterEvalQ(cl, { library(data.table); library(survival) })
A <- rbindlist(parLapplyLB(cl, order(-pc$cox_cases), att)); stopCluster(cl)
A <- merge(pc[, .(phecode, description, group)], A, by = "phecode"); A[, FDR_PMBS := p.adjust(p_PMBS, "BH")]
fwrite(A[order(-attenuation)], file.path(OUT, "attenuation_MBS_HR_by_PMBS.csv"))
good <- A[HR_MBS > 1.05]   # 仅看 MBS 关联明确为正的终点，避免分母接近 0
sm <- data.table(endpoints = nrow(A), endpoints_MBS_HR_gt1.05 = nrow(good), median_attenuation = median(good$attenuation), IQR_lo = quantile(good$attenuation, .25), IQR_hi = quantile(good$attenuation, .75),
                 share_PMBS_FDR05 = mean(A$FDR_PMBS < 0.05))
fwrite(sm, file.path(OUT, "attenuation_summary.csv")); print(sm)
key <- A[description %in% c("Renal failure", "Ischemic Heart Disease", "Chronic liver disease and cirrhosis", "Congestive heart failure; nonhypertensive", "Sleep disorders", "Gout and other crystal arthropathies")]
print(key[, .(description, HR_MBS = round(HR_MBS, 2), HR_adj = round(HR_MBS_adjPMBS, 2), attenuation = round(attenuation, 2), HR_PMBS = round(HR_PMBS_perSD_adjMBS, 2))])
log_msg("(a) median attenuation of MBS HR after PMBS adjustment: ", round(sm$median_attenuation, 3))
})
log_msg("step 14_mechanism_attenuation.R done in ", round(as.numeric(difftime(Sys.time(), t_step, units = "mins")), 1), " min")

# ============================================================================
# STEP 12  15_mechanism_enrichment.R  (Gene Ontology enrichment)
# ============================================================================
Sys.setenv(STEP = "15_mechanism_enrichment")
t_step <- Sys.time()
local({
# 15_mechanism_enrichment.R —— PMBS 机制线索 (3)：功能富集（背景 = 实际测得的 2,919 个蛋白，而非全基因组）
suppressPackageStartupMessages({ library(clusterProfiler); library(org.Hs.eg.db) })
OUT <- file.path(ROOT, "06_mechanism", "tables")
alias <- c(NTproBNP = "NPPB", CCN5 = "CCN5", MENT = "MENT", NHLRC3 = "NHLRC3")
to_sym <- function(x) { y <- ifelse(x %in% names(alias), alias[x], x); y }
S <- fread(file.path(OUT, "protein_component_summary.csv")); R <- fread(file.path(OUT, "protein_component_associations_all.csv"))
univ <- to_sym(S$protein)
ok <- univ %in% keys(org.Hs.eg.db, keytype = "SYMBOL"); log_msg("symbols mapped: ", sum(ok), " / ", length(univ), "; unmapped: ", paste(head(univ[!ok], 15), collapse = ","))
ora <- function(genes, label, ont = "BP") {
  genes <- intersect(to_sym(genes), univ[ok]); if (length(genes) < 5) return(NULL)
  e <- tryCatch(enrichGO(genes, OrgDb = org.Hs.eg.db, keyType = "SYMBOL", ont = ont, universe = univ[ok], pAdjustMethod = "BH",
                         pvalueCutoff = 1, qvalueCutoff = 1, minGSSize = 5, maxGSSize = 500, readable = FALSE), error = function(e) NULL)
  if (is.null(e) || nrow(e@result) == 0) return(NULL)
  d <- as.data.table(e@result); d[, `:=`(set = label, n_genes = length(genes), ontology = ont)]; d
}
sets <- list("PMBS 76 proteins" = S[in_PMBS == TRUE, protein],
             "PMBS positive weight" = S[in_PMBS == TRUE & PMBS_coefficient > 0, protein],
             "PMBS negative weight" = S[in_PMBS == TRUE & PMBS_coefficient < 0, protein],
             "Core proteins (>=4 components)" = S[grepl("^core", class), protein])
for (cn in unique(R$component)) sets[[paste0("Specific: ", cn)]] <- R[component == cn & replicated_B == TRUE, protein]
res <- rbindlist(lapply(names(sets), function(n) rbindlist(list(ora(sets[[n]], n, "BP"), ora(sets[[n]], n, "MF")), fill = TRUE)), fill = TRUE)
res[, GeneRatioN := as.numeric(sub("/.*", "", GeneRatio))]
fwrite(res[order(set, p.adjust)], file.path(OUT, "GO_ORA_all_sets.csv"))
top <- res[p.adjust < 0.05][order(set, p.adjust)][, head(.SD, 8), by = set]; print(top[, .(set, ontology, Description, GeneRatio, p.adjust = signif(p.adjust, 2))])
log_msg("sets with FDR<0.05 terms: ", paste(unique(res[p.adjust < 0.05, set]), collapse = " | "))

# GSEA：按蛋白-MBS 回归 t 值排序（全部 2,919 蛋白）
lm <- fread(file.path(TAB, "S04_protein_MBS_linear_regression_all.csv")); lm[, sym := to_sym(protein)]; lm <- lm[sym %in% univ[ok]]
# 同一基因符号可能对应多条蛋白记录（如别名 NTproBNP->NPPB 与面板中已有 NPPB），
# gseGO 要求 names(stats) 唯一：保留 |t| 最大的一条
lm <- lm[order(sym, -abs(t_value))][!duplicated(sym)]
rk <- sort(setNames(lm$t_value, lm$sym), decreasing = TRUE)
set.seed(SEED)
g <- tryCatch(gseGO(rk, OrgDb = org.Hs.eg.db, keyType = "SYMBOL", ont = "BP", minGSSize = 8, maxGSSize = 300, pvalueCutoff = 1, eps = 0, seed = FALSE), error = function(e) { log_msg("gseGO error: ", conditionMessage(e)); NULL })
if (!is.null(g)) { gd <- as.data.table(g@result)[order(p.adjust)]; fwrite(gd, file.path(OUT, "GSEA_GO_BP_MBS_ranked.csv"))
  print(gd[p.adjust < 0.05][order(-abs(NES))][1:20, .(Description, NES = round(NES, 2), size = setSize, p.adjust = signif(p.adjust, 2))]); log_msg("GSEA significant terms: ", sum(gd$p.adjust < 0.05)) }
log_msg("done")
})
log_msg("step 15_mechanism_enrichment.R done in ", round(as.numeric(difftime(Sys.time(), t_step, units = "mins")), 1), " min")

# ============================================================================
# STEP 13  16_supercore.R  (four-dimension ranking and top-k scores)
# ============================================================================
Sys.setenv(STEP = "16_supercore")
t_step <- Sys.time()
local({
# 16_supercore.R —— PMBS 中有没有"超级核心蛋白"？
# 四个互补维度：(1) 权重 (2) drop-one 对验证集 R² 的贡献 (3) 跨代谢轴的广度 (4) 在 MBS 之外的疾病覆盖面；
# 再用"前 k 个蛋白"曲线确定最小核心面板，并评估其在验证队列与增量预测上的表现。
source(HELPER)
library(parallel); library(glmnet); library(caret); library(pROC)
t0 <- Sys.time(); set.seed(SEED)
OUT <- file.path(ROOT, "06_mechanism", "tables")

# ---- 数据 ----------------------------------------------------------------------
prm <- fread(file.path(TAB, "S04_frozen_preprocessing_parameters.csv")); PROT <- prm$protein
par <- fread(file.path(TAB, "S04_PMBS_model_parameters.csv"))
coef <- fread(file.path(TAB, "S04_PMBS_protein_coefficients.csv")); P76 <- coef$protein
pro <- fread(OLINK_FILE); setnames(pro, "eid", "f.eid"); pro[, f.eid := as.character(f.eid)]
sp <- fread(file.path(DATA, "proteomic_split.csv"), colClasses = list(character = "f.eid"))
coh <- fread(file.path(DATA, "cohort.csv.gz"), colClasses = list(character = "f.eid"))
dat <- merge(sp, coh, by = "f.eid"); dat <- merge(dat, pro[, c("f.eid", P76), with = FALSE], by = "f.eid")
ix <- match(P76, PROT)
for (j in seq_along(P76)) { v <- P76[j]; x <- dat[[v]]; x[is.na(x)] <- prm$imputation_mean[ix[j]]; set(dat, j = v, value = (x - prm$scaling_mean[ix[j]]) / prm$scaling_sd[ix[j]]) }
isE <- dat$split == "Early"; y <- dat$MBS
XA <- cbind(as.matrix(dat[, ..P76]), Age_z = (dat$Age - par$age_mean) / par$age_sd, Male = dat$Sex)
r2 <- function(o, p) 1 - sum((o - p)^2) / sum((o - mean(o))^2)
fit_pred <- function(cols, lam = NULL) {
  pf <- c(rep(1, length(cols) - 2), 0, 0)
  if (is.null(lam)) { set.seed(SEED); fo <- createFolds(factor(y[isE]), k = 10, list = FALSE); cv <- cv.glmnet(XA[isE, cols], y[isE], alpha = 0, foldid = fo, standardize = FALSE, penalty.factor = pf); lam <- cv$lambda.min }
  f <- glmnet(XA[isE, cols], y[isE], alpha = 0, lambda = lam, standardize = FALSE, penalty.factor = pf)
  list(pred = as.numeric(predict(f, XA[!isE, cols])), lam = lam, f = f)
}
base_cols <- c(P76, "Age_z", "Male"); full <- fit_pred(base_cols, par$lambda_min)
R2full <- r2(y[!isE], full$pred); log_msg("full 76 R2 (late) = ", round(R2full, 4))

# ---- (2) drop-one 与 add-one --------------------------------------------------------
M <- rbindlist(lapply(P76, function(v) {
  dr <- fit_pred(setdiff(base_cols, v), par$lambda_min); ao <- lm(y[isE] ~ XA[isE, c(v, "Age_z", "Male")]); pa <- cbind(1, XA[!isE, c(v, "Age_z", "Male")]) %*% coef(ao)
  data.table(protein = v, dropone_dR2 = R2full - r2(y[!isE], dr$pred), addone_R2 = r2(y[!isE], as.numeric(pa)))
}))
M <- merge(M, coef[, .(protein, weight = coefficient)], by = "protein")
log_msg("drop-one dR2: max ", round(max(M$dropone_dR2), 4), "; median ", round(median(M$dropone_dR2), 5))

# ---- (3) 轴广度（来自 13b）----------------------------------------------------------
ax <- fread(file.path(OUT, "PMBS_protein_dominant_axis.csv"))[, .(protein, dominant_axis, n_axes_replicated)]
cs <- fread(file.path(OUT, "protein_component_summary.csv"))[, .(protein, n_comp_A, class)]
M <- merge(merge(M, ax, by = "protein"), cs, by = "protein")

# ---- (4) 疾病覆盖面：MBS 之外，单个蛋白与新发疾病的关联（全蛋白质组队列）---------------
sc <- fread(file.path(DATA, "PMBS_scores.csv.gz"), colClasses = list(character = "f.eid"))
inc <- fread(file.path(TAB, "S05_incremental_Cindex_all_endpoints.csv"), colClasses = list(character = "phecode"))
pc <- fread(file.path(DATA, "phecode_cases_incident100.csv"), colClasses = list(character = "phecode"))[phecode %in% inc$phecode]
dx_first <- fread(file.path(DATA, "dx_first.csv"), colClasses = list(character = c("f.eid", "phecode"))); dx_first[, first_date := as.IDate(first_date)]; setkey(dx_first, phecode)
ex_long <- fread(file.path(DATA, "phecode_exclude_long.csv"), colClasses = "character"); setkey(ex_long, target_phecode)
cohp <- merge(coh, dat[, c("f.eid", P76), with = FALSE], by = "f.eid")
base <- prep_base(cohp, sc)
keep13 <- intersect(names(base), c("f.eid", "death_date", "censor_date", "landmark", "Sex", "MBS", COVARS, P76))
base <- base[, ..keep13]
reach <- function(i) {
  p <- pc$phecode[i]; r <- build_riskset(base, p, pc$outcome_sex[i], dx_first, ex_long); d <- r$d
  rhs0 <- c("MBS", r$covs); out <- vector("list", length(P76))
  for (j in seq_along(P76)) {
    f <- tryCatch(coxph(as.formula(paste("Surv(fu, event) ~", paste(c(paste0("`", P76[j], "`"), rhs0), collapse = " + "))), d), error = function(e) NULL)
    out[[j]] <- if (is.null(f)) data.table(phecode = p, protein = P76[j], beta = NA_real_, p = NA_real_) else data.table(phecode = p, protein = P76[j], beta = coef(f)[1], p = summary(f)$coefficients[1, 5])
  }
  rbindlist(out)
}
cl <- makeCluster(N_CORES); cluster_export(cl, c("base", "pc", "dx_first", "ex_long", "COVARS", "FACTOR_VARS", "build_riskset", "P76", "reach"))
clusterEvalQ(cl, { library(data.table); library(survival) })
RE <- rbindlist(parLapplyLB(cl, order(-pc$cox_cases), reach)); stopCluster(cl)
RE[, FDR := p.adjust(p, "BH"), by = protein]
fwrite(RE, file.path(OUT, "supercore_single_protein_cox_all.csv"))
reach_tab <- RE[, .(disease_reach = sum(FDR < 0.05, na.rm = TRUE), median_absHR_log = median(abs(beta), na.rm = TRUE)), by = protein]
M <- merge(M, reach_tab, by = "protein")

# ---- 综合排名 + 超级核心判定 --------------------------------------------------------
rk <- function(x) frankv(-x, ties.method = "average")
M[, `:=`(r_weight = rk(abs(weight)), r_drop = rk(dropone_dR2), r_axes = rk(n_axes_replicated), r_reach = rk(disease_reach))]
M[, composite_rank := rowMeans(.SD), .SDcols = c("r_weight", "r_drop", "r_axes", "r_reach")]
setorder(M, composite_rank)
M[, supercore := seq_len(.N) <= 10]
fwrite(M, file.path(OUT, "supercore_metrics.csv")); print(M[1:15, .(protein, weight = round(weight, 3), dropone_dR2 = round(dropone_dR2, 4), n_axes_replicated, disease_reach, composite_rank = round(composite_rank, 1))])

# ---- 最小核心面板：前 k 个蛋白（按综合排名）--------------------------------------------
ord <- M$protein
ks <- c(1, 2, 3, 5, 8, 10, 15, 20, 30, 40, 60, 76)
curve <- rbindlist(lapply(ks, function(k) {
  cols <- c(ord[1:k], "Age_z", "Male"); fp <- fit_pred(cols)
  roc_ <- roc(as.integer(y[!isE] >= 3), fp$pred, quiet = TRUE, direction = "<")
  data.table(k = k, R2_late = r2(y[!isE], fp$pred), AUROC_late = as.numeric(auc(roc_)))
}))
curve[, share_of_full_R2 := R2_late / R2full]; print(curve); fwrite(curve, file.path(OUT, "supercore_topk_curve.csv"))
kmin <- curve[share_of_full_R2 >= 0.9, min(k)]; log_msg("smallest k reaching >=90% of full-model validation R2: ", kmin)

# ---- 前 10 个超级核心蛋白单独构成的评分：增量预测 -------------------------------------------
fitk <- function(k) {
  cols <- c(ord[1:k], "Age_z", "Male"); pf <- c(rep(1, k), 0, 0); set.seed(SEED); fo <- createFolds(factor(y[isE]), k = 10, list = FALSE)
  cv <- cv.glmnet(XA[isE, cols], y[isE], alpha = 0, foldid = fo, standardize = FALSE, penalty.factor = pf); lam <- cv$lambda.min
  b <- as.matrix(coef(cv, s = "lambda.min")); oof <- numeric(sum(isE)); XE <- XA[isE, cols]
  for (f in 1:10) { m <- glmnet(XE[fo != f, ], y[isE][fo != f], alpha = 0, lambda = lam, standardize = FALSE, penalty.factor = pf); cc <- as.matrix(coef(m)); oof[fo == f] <- as.numeric(XE[fo == f, ord[1:k]] %*% cc[ord[1:k], 1]) }
  s <- numeric(nrow(XA)); s[isE] <- oof; s[!isE] <- as.numeric(XA[!isE, ord[1:k]] %*% b[ord[1:k], 1]); s
}
K <- 10; sK <- fitk(K); sc2 <- data.table(f.eid = dat$f.eid, split = dat$split, PMBS = sK)
mu <- mean(sc2[split == "Early", PMBS]); sdv <- sd(sc2[split == "Early", PMBS])
base2 <- prep_base(coh, sc2); base2[, PMBS_z := (PMBS - mu) / sdv]; bE <- base2[split == "Early"]; bL <- base2[split == "Late"]
cidx <- function(t, e, s) tryCatch(suppressWarnings(concordance(Surv(t, e) ~ s, reverse = TRUE)$concordance), error = function(e) NA_real_)
one <- function(i) {
  p <- pc$phecode[i]; sx <- pc$outcome_sex[i]
  de <- build_riskset(bE, p, sx, dx_first, ex_long); dl <- build_riskset(bL, p, sx, dx_first, ex_long); covs <- de$covs; de <- de$d; dl <- dl$d
  for (v in intersect(covs, FACTOR_VARS)) dl[[v]] <- factor(as.character(dl[[v]]), levels = levels(de[[v]]))
  dl <- dl[complete.cases(dl[, c(covs, "MBS", "PMBS_z"), with = FALSE])]
  fm <- function(rhs) as.formula(paste("Surv(fu, event) ~", paste(c(rhs, covs), collapse = " + ")))
  fB <- tryCatch(coxph(fm("MBS"), de), error = function(e) NULL); fC <- tryCatch(coxph(fm(c("MBS", "PMBS_z")), de), error = function(e) NULL)
  if (is.null(fB) || is.null(fC)) return(NULL)
  dC <- cidx(dl$fu, dl$event, predict(fC, dl, type = "lp")) - cidx(dl$fu, dl$event, predict(fB, dl, type = "lp"))
  lB <- coxph(fm("MBS"), dl); lC <- coxph(fm(c("MBS", "PMBS_z")), dl)
  data.table(phecode = p, dC_top = dC, p_LRT_top = anova(lB, lC)[2, "Pr(>|Chi|)"])
}
cl <- makeCluster(N_CORES); cluster_export(cl, c("bE", "bL", "pc", "dx_first", "ex_long", "COVARS", "FACTOR_VARS", "build_riskset", "cidx", "one"))
clusterEvalQ(cl, { library(data.table); library(survival) })
B <- rbindlist(parLapplyLB(cl, order(-pc$cox_cases), one)); stopCluster(cl); B[, FDR_top := p.adjust(p_LRT_top, "BH")]
cmp <- merge(inc[, .(phecode, description, dC_76 = dC_CB, FDR_76 = FDR_LRT)], B, by = "phecode")
cmp[, `:=`(sig76 = dC_76 > 0 & FDR_76 < 0.05, sigTop = dC_top > 0 & FDR_top < 0.05)]
fwrite(cmp, file.path(OUT, "supercore_top10_incremental.csv"))
res <- data.table(k = K, median_dC_76 = median(cmp$dC_76), median_dC_top = median(cmp$dC_top), n_sig_76 = sum(cmp$sig76), n_sig_top = sum(cmp$sigTop), n_both = sum(cmp$sig76 & cmp$sigTop), cor_dC = cor(cmp$dC_76, cmp$dC_top),
                  frac_of_76_gain = median(cmp$dC_top) / median(cmp$dC_76))
fwrite(res, file.path(OUT, "supercore_top10_incremental_summary.csv")); print(t(res))
log_msg("done in ", round(difftime(Sys.time(), t0, units = "mins"), 1), " min")
})
log_msg("step 16_supercore.R done in ", round(as.numeric(difftime(Sys.time(), t_step, units = "mins")), 1), " min")

# ============================================================================
# STEP 14  16b_supercore_figure.R  (Figure 6)
# ============================================================================
Sys.setenv(STEP = "16b_supercore_figure")
t_step <- Sys.time()
local({
# 16b_supercore_figure.R —— "超级核心蛋白"判定（趋同标准）与图 6
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
OUT <- file.path(ROOT, "06_mechanism"); T <- file.path(OUT, "tables"); MM <- 1 / 25.4
th <- theme_classic(base_size = 6.5, base_family = "Arial") + theme(plot.tag = element_text(face = "bold", size = 9), axis.text = element_text(colour = "black"))
m <- fread(file.path(T, "supercore_metrics.csv"))
# 趋同标准：在四个维度（权重、drop-one、轴广度、疾病覆盖）中至少三个维度进入前 20 名
m[, n_top20 := (r_weight <= 20) + (r_drop <= 20) + (r_axes <= 20) + (r_reach <= 20)]
m[, convergent := n_top20 >= 3]
fwrite(m, file.path(T, "supercore_metrics.csv"))
cat("convergent proteins:", paste(m[convergent == TRUE, protein], collapse = ", "), "\n")
cat("n top20 distribution:\n"); print(table(m$n_top20))
top <- m[order(composite_rank)][1:20]
long <- melt(top[, .(protein, weight = r_weight, drop = r_drop, axes = r_axes, reach = r_reach)], id.vars = "protein", variable.name = "dimension", value.name = "rank")
long[, dimension := factor(dimension, levels = c("weight", "drop", "axes", "reach"),
                           labels = c("PMBS\nweight", "Leave-one-protein-out\nΔR²", "Metabolic trait\nassociations", "Disease\nassociations"))]
long[, protein := factor(protein, levels = rev(top$protein))]
a <- ggplot(long, aes(dimension, protein, fill = rank)) + geom_tile(colour = "white") + geom_text(aes(label = round(rank)), size = 1.9) +
  scale_fill_gradient(low = "#B2182B", high = "#F7F7F7", limits = c(1, 76), name = "Rank") + labs(x = NULL, y = NULL) + th + theme(axis.text.x = element_text(angle = 30, hjust = 1))
lab <- m[convergent == TRUE, .(protein, x = abs(weight), y = disease_reach)]
lab[, `:=`(dx = 0, dy = 6, hj = 0.5, vj = 0)]
lab[protein == "MYL3", `:=`(dx = -0.0015, hj = 1)]
lab[protein == "NCAN", `:=`(dy = 24)]
lab[protein == "IGFBP1", `:=`(dy = -6, vj = 1)]
lab[protein == "IL32", `:=`(dx = 0.0015, dy = -6, hj = 0, vj = 1)]
lab[protein == "VWC2", `:=`(dx = 0.0020, hj = 0)]
lab[protein == "SHBG", `:=`(dx = -0.0015, hj = 1)]
lab[protein == "LPL", `:=`(dx = 0.0015, hj = 0)]
lab[protein == "MXRA8", `:=`(dy = 18)]
lab[protein == "FGA", `:=`(dy = 14)]
lab[protein == "FABP4", `:=`(dy = 14)]
b <- ggplot(m, aes(abs(weight), disease_reach, colour = convergent)) + geom_point(size = 1) +
  geom_text(data = lab, aes(x + dx, y + dy, label = protein, hjust = hj, vjust = vj), size = 1.9, colour = "black", show.legend = FALSE) +
  scale_colour_manual(values = c("TRUE" = "#B2182B", "FALSE" = "grey55"), guide = "none") +
  labs(x = "|PMBS weight|", y = "Number of associated disease endpoints") + th + theme(legend.position = "none")
cv <- fread(file.path(T, "supercore_topk_curve.csv"))
c <- ggplot(cv, aes(k)) + geom_line(aes(y = share_of_full_R2, colour = "Fraction of full-model R²"), linewidth = 0.5) + geom_point(aes(y = share_of_full_R2, colour = "Fraction of full-model R²"), size = 0.9) +
  geom_line(aes(y = AUROC_late, colour = "AUROC for MBS ≥ 3"), linewidth = 0.5) + geom_point(aes(y = AUROC_late, colour = "AUROC for MBS ≥ 3"), size = 0.9) +
  geom_hline(yintercept = 0.9, linetype = 3, colour = "grey50", linewidth = 0.3) + scale_x_log10(breaks = c(1, 2, 5, 10, 20, 40, 76)) +
  scale_colour_manual(values = c("#2166AC", "#B2182B"), name = NULL) + labs(x = "Number of proteins", y = "Model performance") + th + theme(legend.position = c(0.7, 0.2))
inc <- fread(file.path(T, "supercore_top10_incremental.csv"))
d <- ggplot(inc, aes(dC_76, dC_top)) + geom_abline(linetype = 2, colour = "grey50", linewidth = 0.3) + geom_point(size = 0.7, alpha = 0.6, colour = "#2166AC") +
  labs(x = "ΔC-index (76-protein score)", y = "ΔC-index (10-protein score)") + th
fig <- (a | b) / (c | d) + plot_annotation(tag_levels = "a")
ggsave(file.path(OUT, "figures", "Fig6_supercore.pdf"), fig, width = 183 * MM, height = 150 * MM, device = cairo_pdf)
ggsave(file.path(OUT, "figures", "Fig6_supercore.png"), fig, width = 183 * MM, height = 150 * MM, dpi = 600)
ggsave(file.path(OUT, "figures", "Fig6_supercore.tif"), fig, width = 183 * MM, height = 150 * MM, dpi = 600, compression = "lzw")
cat("done\n")
})
log_msg("step 16b_supercore_figure.R done in ", round(as.numeric(difftime(Sys.time(), t_step, units = "mins")), 1), " min")

# ============================================================================
# STEP 15  17_calibration_nri.R  (calibration slopes and continuous NRI)
# ============================================================================
Sys.setenv(STEP = "17_calibration_nri")
t_step <- Sys.time()
local({
# 17_calibration_nri.R —— 校准斜率（模型 B、C）与 10 年风险的连续 NRI（生存版，Pencina 2011）；冻结推导队列模型，评估验证队列
source(HELPER)
library(parallel)
coh <- fread(file.path(DATA, "cohort.csv.gz"), colClasses = list(character = "f.eid"))
sc <- fread(file.path(DATA, "PMBS_scores.csv.gz"), colClasses = list(character = "f.eid"))
par <- fread(file.path(TAB, "S04_PMBS_model_parameters.csv"))
inc <- fread(file.path(TAB, "S05_incremental_Cindex_all_endpoints.csv"), colClasses = list(character = "phecode"))
pc <- fread(file.path(DATA, "phecode_cases_incident100.csv"), colClasses = list(character = "phecode"))[phecode %in% inc$phecode]
dx_first <- fread(file.path(DATA, "dx_first.csv"), colClasses = list(character = c("f.eid", "phecode"))); dx_first[, first_date := as.IDate(first_date)]; setkey(dx_first, phecode)
ex_long <- fread(file.path(DATA, "phecode_exclude_long.csv"), colClasses = "character"); setkey(ex_long, target_phecode)
base <- prep_base(coh, sc); base[, PMBS_z := (PMBS - par$early_PMBS_mean) / par$early_PMBS_sd]
keep15 <- intersect(names(base), c("f.eid", "death_date", "censor_date", "landmark", "Sex", "MBS", "PMBS_z", "split", COVARS))
base <- base[, ..keep15]
bE <- base[split == "Early"]; bL <- base[split == "Late"]
TT <- 10; NB <- 200

km_risk <- function(t, e, idx, tt) { if (sum(idx) < 5) return(NA_real_); s <- summary(survfit(Surv(t[idx], e[idx]) ~ 1), times = tt, extend = TRUE); 1 - s$surv }
nri_fun <- function(t, e, pB, pC, tt) {
  up <- pC > pB; dn <- pC < pB; n <- length(t)
  RE <- km_risk(t, e, rep(TRUE, n), tt); Ru <- km_risk(t, e, up, tt); Rd <- km_risk(t, e, dn, tt)
  pu <- mean(up); pd <- mean(dn)
  if (anyNA(c(RE, Ru, Rd)) || RE <= 0 || RE >= 1) return(c(NA, NA, NA))
  pue <- Ru * pu / RE; pde <- Rd * pd / RE; pune <- (1 - Ru) * pu / (1 - RE); pdne <- (1 - Rd) * pd / (1 - RE)
  c((pue - pde) - (pune - pdne), pue - pde, -(pune - pdne))
}
one <- function(i) {
  p <- pc$phecode[i]; sx <- pc$outcome_sex[i]
  de <- build_riskset(bE, p, sx, dx_first, ex_long); covs <- de$covs; de <- de$d
  dl <- build_riskset(bL, p, sx, dx_first, ex_long)$d
  for (v in intersect(covs, FACTOR_VARS)) dl[[v]] <- factor(as.character(dl[[v]]), levels = levels(de[[v]]))
  dl <- dl[complete.cases(dl[, c(covs, "MBS", "PMBS_z"), with = FALSE])]
  fm <- function(rhs) as.formula(paste("Surv(fu, event) ~", paste(c(rhs, covs), collapse = " + ")))
  fB <- tryCatch(coxph(fm("MBS"), de), error = function(e) NULL); fC <- tryCatch(coxph(fm(c("MBS", "PMBS_z")), de), error = function(e) NULL)
  if (is.null(fB) || is.null(fC)) return(NULL)
  lpB <- as.numeric(predict(fB, dl, type = "lp")); lpC <- as.numeric(predict(fC, dl, type = "lp"))
  H <- function(f) { b <- basehaz(f, centered = TRUE); approx(b$time, b$hazard, xout = TT, rule = 2)$y }
  pB <- 1 - exp(-H(fB) * exp(lpB)); pC <- 1 - exp(-H(fC) * exp(lpC))
  slope <- function(lp) { f <- tryCatch(coxph(Surv(dl$fu, dl$event) ~ lp), error = function(e) NULL); if (is.null(f)) c(NA, NA, NA) else c(coef(f), confint(f)) }
  sB <- slope(lpB); sC <- slope(lpC)
  nri <- nri_fun(dl$fu, dl$event, pB, pC, TT)
  ci <- c(NA, NA)
  if (isTRUE(pc$phecode[i] %in% inc[improved == TRUE, phecode])) {
    set.seed(SEED + i); bt <- replicate(NB, { ix <- sample.int(nrow(dl), replace = TRUE); nri_fun(dl$fu[ix], dl$event[ix], pB[ix], pC[ix], TT)[1] })
    ci <- quantile(bt, c(.025, .975), na.rm = TRUE)
  }
  data.table(phecode = p, n = nrow(dl), events = sum(dl$event), mean_risk10_B = mean(pB), mean_risk10_C = mean(pC), KM_risk10 = km_risk(dl$fu, dl$event, rep(TRUE, nrow(dl)), TT),
             calib_slope_B = sB[1], calib_slope_C = sC[1], NRI = nri[1], NRI_events = nri[2], NRI_nonevents = nri[3], NRI_lo = ci[1], NRI_hi = ci[2])
}
cl <- makeCluster(N_CORES); cluster_export(cl, c("bE", "bL", "pc", "inc", "dx_first", "ex_long", "COVARS", "FACTOR_VARS", "build_riskset", "km_risk", "nri_fun", "one", "TT", "NB", "SEED"))
clusterEvalQ(cl, { library(data.table); library(survival) })
R <- rbindlist(parLapplyLB(cl, order(-pc$cox_cases), one)); stopCluster(cl)
R <- merge(inc[, .(phecode, description, group, improved, dC_CB)], R, by = "phecode")
fwrite(R[order(-NRI)], file.path(TAB, "S17_calibration_NRI_all_endpoints.csv"))
imp <- R[improved == TRUE]
sm <- data.table(endpoints = nrow(R), median_calib_slope_B = median(R$calib_slope_B, na.rm = TRUE), median_calib_slope_C = median(R$calib_slope_C, na.rm = TRUE),
                 share_slope_C_within_0.8_1.2 = mean(R$calib_slope_C > 0.8 & R$calib_slope_C < 1.2, na.rm = TRUE),
                 median_NRI_all = median(R$NRI, na.rm = TRUE), median_NRI_improved = median(imp$NRI, na.rm = TRUE), improved_n = nrow(imp),
                 improved_NRI_CI_gt0 = sum(imp$NRI_lo > 0, na.rm = TRUE))
fwrite(sm, file.path(TAB, "S17_calibration_NRI_summary.csv")); print(t(sm))
log_msg("done")
})
log_msg("step 17_calibration_nri.R done in ", round(as.numeric(difftime(Sys.time(), t_step, units = "mins")), 1), " min")

# ============================================================================
# STEP 16  22_merge_incremental_calibration.R  (merged incremental/calibration/NRI file)
# ============================================================================
Sys.setenv(STEP = "22_merge_incremental_calibration")
t_step <- Sys.time()
local({
# 22_merge_incremental_calibration.R —— merge incremental, calibration and NRI results
# Reproduces S17_incremental_with_calibration_ge200.csv (used by Fig 3/6 scripts and the supplement)

inc <- fread(file.path(TAB, "S05_incremental_Cindex_all_endpoints.csv"), colClasses = list(character = "phecode"))
nri <- fread(file.path(TAB, "S17_calibration_NRI_all_endpoints.csv"), colClasses = list(character = "phecode"))
m <- merge(inc, nri[, .(phecode, calib_slope_B, calib_slope_C, NRI, NRI_lo, NRI_hi)],
           by = "phecode", all.x = TRUE)
m[, ge200 := events_early >= 200 & events_late >= 200]
m[, FDR_LRT_ge200      := NA_real_]
m[, FDR_LRT_cont_ge200 := NA_real_]
m[ge200 == TRUE, FDR_LRT_ge200      := p.adjust(p_LRT_PMBS, "BH")]
m[ge200 == TRUE, FDR_LRT_cont_ge200 := p.adjust(p_LRT_PMBS_cont, "BH")]
m[, improved_ge200      := ge200 & dC_CB_lo   > 0 & FDR_LRT_ge200      < 0.05]
m[, improved_cont_ge200 := ge200 & dC_C2B2_lo > 0 & FDR_LRT_cont_ge200 < 0.05]

setcolorder(m, c("phecode", "description", "group", "outcome_sex", "eligible", "reason",
                 "n_early", "events_early", "n_late", "events_late",
                 "C_A", "C_B", "C_B2", "C_C", "C_C2",
                 "dC_CB", "dC_CB_lo", "dC_CB_hi", "dC_C2B2", "dC_C2B2_lo", "dC_C2B2_hi", "dC_BA",
                 "HR_PMBS_adjMBS", "HR_lo", "HR_hi", "p_LRT_PMBS",
                 "HR_PMBS_adjMBS_cont", "p_LRT_PMBS_cont", "FDR_LRT", "FDR_LRT_cont",
                 "improved", "improved_vs_enhanced",
                 "calib_slope_B", "calib_slope_C", "NRI", "NRI_lo", "NRI_hi",
                 "ge200", "FDR_LRT_ge200", "FDR_LRT_cont_ge200", "improved_ge200", "improved_cont_ge200"))
fwrite(m, file.path(TAB, "S17_incremental_with_calibration_ge200.csv"))
print(m[, .(n = .N, ge200 = sum(ge200), improved = sum(improved_ge200), improved_cont = sum(improved_cont_ge200))])
log_msg("done")
})
log_msg("step 22_merge_incremental_calibration.R done in ", round(as.numeric(difftime(Sys.time(), t_step, units = "mins")), 1), " min")

# ============================================================================
# STEP 19  19_pmbs_subgroups.R  (Supplementary Table 7)
# ============================================================================
Sys.setenv(STEP = "19_pmbs_subgroups")
t_step <- Sys.time()
local({
# 19_pmbs_subgroups.R —— validation-cohort PMBS performance by subgroup
# Reproduces Supplementary Table 7 (S04_PMBS_subgroup_performance_validation.csv)
suppressPackageStartupMessages({ library(pROC) })

sc  <- fread(file.path(DATA, "PMBS_scores.csv.gz"), colClasses = list(character = "f.eid"))
coh <- fread(file.path(DATA, "cohort.csv.gz"), colClasses = list(character = "f.eid"))
d <- merge(sc[split == "Late", .(f.eid, MBS, PMBS, pred)],
           coh[, .(f.eid, Sex, Age, White_race, Townsend_deprivation_index)], by = "f.eid")
d <- d[!is.na(pred) & !is.na(MBS)]

r2 <- function(y, p) 1 - sum((y - p)^2) / sum((y - mean(y))^2)
auc_ci <- function(y, p) {
  r <- pROC::roc(as.integer(y >= 3), p, quiet = TRUE)
  ci <- as.numeric(pROC::ci.auc(r, method = "delong"))
  c(est = as.numeric(r$auc), lo = ci[1], hi = ci[3])
}
boot_r2 <- function(y, p, B = 500) {
  set.seed(SEED)
  v <- replicate(B, { i <- sample.int(length(y), replace = TRUE); r2(y[i], p[i]) })
  quantile(v, c(0.025, 0.975), na.rm = TRUE)
}

dep_med <- median(d$Townsend_deprivation_index, na.rm = TRUE)
groups <- list(
  "All"                = rep(TRUE, nrow(d)),
  "Women"              = d$Sex == 0,
  "Men"                = d$Sex == 1,
  "Age < 60 years"     = d$Age < 60,
  "Age \u2265 60 years" = d$Age >= 60,
  "White"              = d$White_race == 1,
  "Non-White"          = d$White_race == 0,
  "Less deprived"      = d$Townsend_deprivation_index < dep_med,
  "More deprived"      = d$Townsend_deprivation_index >= dep_med
)

out <- rbindlist(lapply(names(groups), function(g) {
  idx <- groups[[g]]; y <- d$MBS[idx]; p <- d$pred[idx]; s <- d$PMBS[idx]
  br <- boot_r2(y, p); ac <- auc_ci(y, s)
  rbind(
    data.table(subgroup = g, n = sum(idx), metric = "R\u00b2",
               est = r2(y, p), lo = as.numeric(br[1]), hi = as.numeric(br[2])),
    data.table(subgroup = g, n = sum(idx), metric = "AUROC",
               est = ac["est"], lo = ac["lo"], hi = ac["hi"])
  )
}))

fwrite(out, file.path(TAB, "S04_PMBS_subgroup_performance_validation.csv"))
print(out)
log_msg("done")
})
log_msg("step 19_pmbs_subgroups.R done in ", round(as.numeric(difftime(Sys.time(), t_step, units = "mins")), 1), " min")
# ============================================================================
# STEP 17  10b_natcomms_figures_original_logic.R  (Figures 1-4)
# ============================================================================
Sys.setenv(STEP = "10b_natcomms_figures_original_logic")
t_step <- Sys.time()
local({
# 10b_natcomms_figures_original_logic.R —— 图 1–4 回到原稿的逻辑架构（Nat Commun 规格：183 mm、5–7 pt、小写粗体面板标签）
#  Fig1 PheWAS 左右森林图（连续 MBS | HMB vs MH）；Fig2 PMBS a 系数 b 袋外散点 c 验证散点 d ROC (+ e 解释方差)；
#  Fig3 按系统的 ΔC 森林图；Fig4 联合分层（a MBS 构成 b HMB 内高 vs 低 c 三栏森林图）
suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(openxlsx) })
OUT <- file.path(ROOT, "05_NatCommun"); FIGN <- file.path(PROJ, "01_投稿文件", "figures"); MM <- 1 / 25.4
th <- theme_classic(base_size = 6.5, base_family = "Arial") +
  theme(plot.tag = element_text(face = "bold", size = 9), legend.key.size = unit(2.5, "mm"), legend.text = element_text(size = 5.5),
        axis.text = element_text(colour = "black"), strip.background = element_blank(), strip.text = element_text(size = 6.5))
sys_cols <- c("circulatory system" = "#D55E00", "dermatologic" = "#F0E442", "digestive" = "#009E73", "endocrine/metabolic" = "#0072B2",
              "genitourinary" = "#CC79A7", "hematopoietic" = "#56B4E9", "infectious diseases" = "#44AA99", "mental disorders" = "#882255",
              "musculoskeletal" = "#E69F00", "neoplasms" = "#332288", "neurological" = "#AA4499", "respiratory" = "#000000", "sense organs" = "#999999")  # Okabe-Ito/Tol 色盲友好
short <- function(x, n = 40) ifelse(nchar(x) > n, paste0(substr(x, 1, n - 1), "…"), x)
save_fig <- function(p, name, w, h) {
  ggsave(file.path(FIGN, paste0(name, ".pdf")), p, width = w * MM, height = h * MM, device = cairo_pdf)
  ggsave(file.path(FIGN, paste0(name, ".png")), p, width = w * MM, height = h * MM, dpi = 600)
}
fplot <- function(d, title, xl = "Hazard ratio (95% CI)", yfont = 4.3) {
  d <- copy(d); d[, lab := factor(label, levels = rev(unique(label)))]
  ggplot(d, aes(HR, lab, colour = group)) + geom_vline(xintercept = 1, linetype = 2, colour = "grey50", linewidth = 0.3) +
    geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.3, orientation = "y") + geom_point(size = 0.8) + scale_x_log10() +
    scale_colour_manual(values = sys_cols, name = NULL) + labs(x = xl, y = NULL, title = title) + th +
    theme(axis.text.y = element_text(size = yfont), plot.title = element_text(size = 6.5, face = "plain")) + guides(colour = guide_legend(nrow = 3))
}
SDATA <- list()
topN <- function(d, kk) d[order(group, FDR, -HR)][, .SD[seq_len(min(kk, .N))], by = group][order(group, -HR)]

# ============== Figure 1：PheWAS（原稿左右面板逻辑）==============
library(data.table); library(ggplot2); library(patchwork)
ph <- fread(file.path(TAB, "S03_phewas_all_models.csv"), colClasses = list(character = "phecode"))

wrap_lab <- function(x, width = 38)
  vapply(x, function(s) paste(strwrap(s, width = width), collapse = "\n"), character(1))

sys_cols <- c("circulatory system" = "#D55E00", "dermatologic" = "#F0E442",
              "digestive" = "#009E73", "endocrine/metabolic" = "#0072B2",
              "genitourinary" = "#CC79A7", "hematopoietic" = "#56B4E9",
              "infectious diseases" = "#44AA99", "mental disorders" = "#882255",
              "musculoskeletal" = "#E69F00", "neoplasms" = "#332288",
              "neurological" = "#AA4499", "respiratory" = "#000000",
              "sense organs" = "#999999")

th <- theme_classic(base_size = 6.5, base_family = "Arial") +
  theme(plot.tag = element_text(face = "bold", size = 9),
        legend.key.size = unit(2.5, "mm"), legend.text = element_text(size = 5.5),
        axis.text = element_text(colour = "black"), strip.background = element_blank())

fplot <- function(d, title, xl = "Hazard ratio (95% CI)", yfont = 4.3) {
  d <- copy(d); d[, lab := factor(label, levels = rev(unique(label)))]
  ggplot(d, aes(HR, lab, colour = group)) +
    geom_vline(xintercept = 1, linetype = 2, colour = "grey50", linewidth = 0.3) +
    geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.3, orientation = "y") +
    geom_point(size = 0.8) + scale_x_log10() +
    scale_colour_manual(values = sys_cols, name = NULL) +
    labs(x = xl, y = NULL, title = title) + th +
    theme(axis.text.y = element_text(size = yfont, lineheight = 0.8),
          plot.title = element_text(size = 6.5, face = "plain")) +
    guides(colour = guide_legend(nrow = 3))
}

topN <- function(d, kk) d[order(group, FDR, -HR)][, .SD[seq_len(min(kk, .N))], by = group][order(group, -HR)]

tl <- function(d) d[!grepl("[.]", phecode) & FDR < 0.05]
a <- tl(ph[model == "continuous"]);                    a[, `:=`(lo = lower95, hi = upper95, label = wrap_lab(description))]
b <- tl(ph[model == "group" & term == "MBS_groupHMB"]); b[, `:=`(lo = lower95, hi = upper95, label = wrap_lab(description))]
a5 <- topN(a, 5); b5 <- topN(b, 5)

f1 <- (fplot(a5, "Per 1-point higher MBS") | fplot(b5, "HMB vs MH")) +
  plot_layout(guides = "collect") & theme(legend.position = "bottom")
f1 <- f1 + plot_annotation(tag_levels = "a")
f1
ggsave(file.path(FIGN, "Fig1_phewas_wrapped.pdf"), f1, width = 183/25.4, height = 235/25.4, device = cairo_pdf)
ggsave(file.path(FIGN, "Fig1_phewas_wrapped.png"), f1, width = 183/25.4, height = 235/25.4, dpi = 600)

# ============== Figure 2：PMBS（投稿版 A–F：系数/推导/验证/ROC/解释方差/亚组）==============
co <- fread(file.path(TAB, "S04_PMBS_protein_coefficients.csv"))
cc <- rbind(co[order(-coefficient)][1:10], co[order(coefficient)][1:10]); cc[, protein := factor(protein, levels = rev(protein))]
pa <- ggplot(cc, aes(coefficient, protein, fill = coefficient > 0)) + geom_col(width = 0.75) + geom_vline(xintercept = 0, linewidth = 0.3) +
  scale_fill_manual(values = c("TRUE" = "#E64B35", "FALSE" = "#3C8DDE"), guide = "none") + labs(x = "Ridge coefficient", y = NULL) + th
sc <- fread(file.path(DATA, "PMBS_scores.csv.gz")); perf <- fread(file.path(TAB, "S04_PMBS_performance.csv")); cls <- fread(file.path(TAB, "S04_PMBS_HMB_discrimination.csv"))
scat <- function(D, pr, ttl) {
  set.seed(1); ann <- sprintf("r = %.3f\nR² = %.3f\nRMSE = %.3f\nMAE = %.3f", pr$Pearson_r, pr$R2, pr$RMSE, pr$MAE)
  ggplot(D, aes(MBS, pred)) + geom_jitter(width = 0.2, alpha = 0.12, size = 0.3, colour = "#2B3A8F", stroke = 0) + geom_smooth(method = "lm", formula = y ~ x, colour = "red", se = FALSE, linewidth = 0.5) +
    annotate("text", x = 0.1, y = 6.4, label = ann, hjust = 0, vjust = 1, size = 1.9) + scale_x_continuous(breaks = 0:5) + labs(x = "MBS", y = "PMBS-predicted MBS", title = ttl) + th + theme(plot.title = element_text(size = 6.5, face = "plain"))
}
pb <- scat(sc[split == "Early"], perf[cohort == "Derivation (10-fold OOF)" & model == "PMBS + age + sex"], "Derivation cohort")
pc <- scat(sc[split == "Late"], perf[cohort == "Validation (frozen)" & model == "PMBS + age + sex"], "Validation cohort")
rr <- rbind(fread(file.path(DATA, "roc_E.csv")), fread(file.path(DATA, "roc_L.csv")))
pd <- ggplot(rr, aes(1 - spec, sens, colour = cohort)) + geom_line(linewidth = 0.5) + geom_abline(linetype = 2, colour = "grey50", linewidth = 0.3) +
  scale_colour_manual(values = c(Derivation = "#D55E00", Validation = "#0072B2"), name = NULL) +
  annotate("text", x = 0.98, y = 0.3, hjust = 1, size = 1.9, label = sprintf("Derivation AUROC %.3f\nValidation AUROC %.3f\nCutoff %.3f", cls$AUROC[1], cls$AUROC[2], cls$cutoff[1])) +
  labs(x = "1 − specificity", y = "Sensitivity") + th + theme(legend.position = c(0.75, 0.1))
# Fig2e 输入：该文件不由本脚本生成，优先从表格目录读取，否则回退到 04_汇总结果
r2d <- fread(resolve_input(file.path(TAB, "S04_variance_explained_by_predictor_set.csv"),
                           file.path(PROJ, "04_汇总结果", "S04_variance_explained_by_predictor_set.csv")))
r2d[, set := factor(set, levels = set)]
pe <- ggplot(r2d, aes(set, R2)) + geom_col(fill = "#6BAED6", width = 0.65) + geom_text(aes(label = sprintf("%.2f", R2)), vjust = -0.3, size = 2) +
  labs(x = NULL, y = "R² for MBS\n(validation cohort)") + ylim(0, 1) + th + theme(axis.text.x = element_text(size = 5, angle = 20, hjust = 1))
# Fig2f 亚组表现（STEP 19 生成的验证队列亚组表；投稿版子图 f）
sg <- fread(file.path(TAB, "S04_PMBS_subgroup_performance_validation.csv"))
sg[, subgroup := factor(subgroup, levels = rev(c("All", "Women", "Men", "Age < 60 years", "Age ≥ 60 years", "White", "Non-White", "Less deprived", "More deprived")))]
sg[, metric := factor(metric, c("AUROC", "R²"))]
sub_panel <- function(met, colr) {
  d <- sg[metric == met]
  ggplot(d, aes(est, subgroup)) + geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.3, orientation = "y") +
    geom_point(size = 0.8, colour = colr) + labs(x = NULL, y = NULL, title = met) + th +
    theme(plot.title = element_text(size = 6.5, face = "plain", hjust = 0.5))
}
pfa <- sub_panel("AUROC", "#0072B2")
pfr <- sub_panel("R²", "#D55E00") + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
pf <- ((pfa | pfr) / wrap_elements(grid::textGrob("Validation cohort performance (95% CI)", gp = grid::gpar(fontsize = 6.5)))) +
  plot_layout(heights = c(1, 0.05))
pf <- wrap_elements(pf)   # 作为整体参与外层编号，只接受标签 f
f2 <- (pa | pb) / (pc | pd) / (pe | pf) + plot_layout(heights = c(1, 1, 1)) + plot_annotation(tag_levels = "a")
save_fig(f2, "Fig2_PMBS", 183, 215)
SDATA[["Fig2a_coefficients"]] <- co; SDATA[["Fig2bc_scores"]] <- sc[, .(split, MBS, PMBS_predicted_MBS = pred)]; SDATA[["Fig2e_variance"]] <- r2d; SDATA[["Fig2f_subgroups"]] <- sg

# ============== Figure 3：增量预测（按系统 ΔC 森林图）==============
inc <- fread(file.path(TAB, "S17_incremental_with_calibration_ge200.csv"), colClasses = list(character = "phecode"))
dl <- rbind(inc[, .(phecode, ge200, comp = "vs. covariates + MBS", d = dC_CB)], inc[, .(phecode, ge200, comp = "vs. covariates + MBS + continuous measures", d = dC_C2B2)])
dl[, ge200 := factor(ge200, c(FALSE, TRUE), c("<200 events in a cohort", "≥200 events in each cohort"))]
pa3 <- ggplot(dl[comp == "vs. covariates + MBS"], aes(d, fill = ge200)) + geom_histogram(bins = 40, alpha = 0.8, position = "identity") + geom_vline(xintercept = 0, linetype = 2, linewidth = 0.3) +
  scale_fill_manual(values = c("#999999", "#0072B2"), name = NULL) + labs(x = "ΔC-index", y = "Number of endpoints") + th + theme(legend.position = c(0.75, 0.8))
sc3 <- ggplot(inc, aes(events_early, calib_slope_C)) + geom_hline(yintercept = 1, linetype = 2, colour = "grey50", linewidth = 0.3) + geom_point(size = 0.6, alpha = 0.6, colour = "#0072B2") +
  geom_smooth(method = "loess", formula = y ~ x, se = FALSE, colour = "#D55E00", linewidth = 0.5) + scale_x_log10() + coord_cartesian(ylim = c(-0.1, 1.3)) +
  geom_vline(xintercept = 200, linetype = 3, colour = "grey50", linewidth = 0.3) + labs(x = "Events in derivation cohort", y = "Calibration slope (validation)") + th
im <- inc[improved_ge200 == TRUE][order(group, -dC_CB)]; im[, label := wrap_lab(description, 42)]
im[, lab := factor(label, levels = rev(unique(label)))]
lg <- rbind(im[, .(lab, group, comp = "vs. Model B", d = dC_CB, lo = dC_CB_lo, hi = dC_CB_hi)], im[, .(lab, group, comp = "vs. Model B2", d = dC_C2B2, lo = dC_C2B2_lo, hi = dC_C2B2_hi)])
pb3 <- ggplot(lg, aes(d, lab, colour = group, shape = comp)) + geom_vline(xintercept = 0, linetype = 2, linewidth = 0.3) +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.25, position = position_dodge(0.6), orientation = "y") + geom_point(size = 0.8, position = position_dodge(0.6)) +
  scale_colour_manual(values = sys_cols, name = NULL) + scale_shape_manual(values = c(16, 18), name = NULL) + labs(x = "ΔC-index (95% bootstrap CI)", y = NULL) + th +
  theme(axis.text.y = element_text(size = 4.5, lineheight = 0.85), legend.position = "bottom", legend.box = "vertical") +
  guides(colour = guide_legend(nrow = 3), shape = "none")
# 比较组图例（vs. Model B / B2）按投稿版放在面板内右侧
leg3 <- cowplot::get_legend(ggplot(lg, aes(d, lab, shape = comp)) + geom_point(colour = "grey20", size = 0.8) +
                              scale_shape_manual(values = c(16, 18), name = NULL) + theme_classic(base_size = 5.5) +
                              guides(shape = guide_legend(override.aes = list(size = 1.8))))
f3 <- ((pa3 | sc3) / pb3) + plot_layout(heights = c(1, 3.6)) + plot_annotation(tag_levels = "a")
f3 <- f3 + inset_element(wrap_elements(leg3) + theme(plot.tag = element_blank()),
                         left = 0.80, bottom = 0.30, right = 0.99, top = 0.40)
f3
ggsave(file.path(FIGN, "Fig3_incremental.pdf"), f3, width = 183/25.4, height = 215/25.4, device = cairo_pdf)
ggsave(file.path(FIGN, "Fig3_incremental.png"), f3, width = 183/25.4, height = 215/25.4, dpi = 600, bg = "white")
#save_fig(f3, "Fig3_incremental", 183, 215); SDATA[["Fig3_all_endpoints"]] <- inc

# ============== Figure 4：联合分层（原稿三栏森林图）==============
# ============== Figure 4：联合分层 ==============
cm <- fread(file.path(TAB, "S06_joint_group_MBS_composition.csv"))
cm[, joint := factor(joint, levels = c("MHLMB_Low", "MHLMB_High", "HMB_Low", "HMB_High"), labels = c("MH/LMB\nlow PMBS", "MH/LMB\nhigh PMBS", "HMB\nlow PMBS", "HMB\nhigh PMBS"))]
cm[, share := N / sum(N), by = joint]
pa4 <- ggplot(cm, aes(joint, share, fill = factor(MBS))) + geom_col(width = 0.7) + scale_fill_brewer(palette = "RdYlBu", direction = -1, name = "MBS") + labs(x = NULL, y = "Proportion of participants") + th + theme(aspect.ratio = 1)

jm <- fread(file.path(TAB, "S06_joint_main.csv"), colClasses = list(character = "phecode"))
pw <- fread(file.path(TAB, "S06_joint_pairwise_contrasts.csv"), colClasses = list(character = "phecode"))[
  comparison == "HMB_High vs HMB_Low (PMBS within HMB)"]
stopifnot(is.character(jm$phecode), is.character(pw$phecode), nrow(pw) == 84L)
jm[, label := wrap_lab(description, 34)]

# ---- 4b：同一结局在两个 MBS 带内的 PMBS 效应 ----
d4 <- merge(jm[comparison == "MHLMB_High vs ref", .(phecode, description, group, HR_mh = HR, FDR_mh = FDR)],
            pw[, .(phecode, HR_hb = HR, FDR_hb = FDR)], by = "phecode")
if (nrow(d4) != nrow(pw)) stop("phecode 未对齐：预期 ", nrow(pw), " 行，实得 ", nrow(d4))
d4[, cls := fifelse(FDR_hb < 0.05, "FDR < 0.05 in both strata",
                    fifelse(FDR_mh < 0.05, "FDR < 0.05 within MH/LMB only", "Not significant"))]
d4[, cls := factor(cls, levels = c("FDR < 0.05 in both strata", "FDR < 0.05 within MH/LMB only", "Not significant"))]
d4[, lab := description]
d4[description == "Chronic renal failure [CKD]", lab := "CKD"]
d4[, vj := fifelse(description == "Arthropathy NOS", 1.7, -0.9)]
lb4 <- d4[cls == "FDR < 0.05 in both strata"]

pb4 <- ggplot(d4, aes(HR_mh, HR_hb)) +
  geom_abline(slope = 1, intercept = 0, linetype = 3, linewidth = 0.3, colour = "grey45") +
  geom_hline(yintercept = 1, linetype = 2, colour = "grey50", linewidth = 0.3) +
  geom_vline(xintercept = 1, linetype = 2, colour = "grey50", linewidth = 0.3) +
  geom_point(aes(colour = cls), size = 0.9, alpha = 0.85) +
  geom_text(data = lb4, aes(label = lab, colour = cls, vjust = vj),
            size = 1.9, hjust = 0.5, check_overlap = TRUE, show.legend = FALSE) +
  scale_colour_manual(values = c("#B2182B", "#E69F00", "#999999"), name = NULL) +
  scale_x_log10(limits = c(0.65, 2), breaks = c(0.7, 1, 1.5, 2)) +
  scale_y_log10(limits = c(0.65, 2), breaks = c(0.7, 1, 1.5, 2)) +
  labs(x = "HR, high versus low PMBS within MH/LMB",
       y = "HR, high versus low PMBS within HMB") +
  th + theme(aspect.ratio = 1, legend.position = c(0.72, 0.14), legend.text = element_text(size = 4))
# ---- 4c：三栏森林图 ----
sel <- jm[comparison == "HMB_High vs ref" & FDR < 0.05 & !grepl("[.]", phecode)]
sel <- topN(sel, 5)
pj <- jm[phecode %in% sel$phecode]
pj <- merge(pj, sel[, .(phecode, ord = seq_len(.N))], by = "phecode")
pj[, `:=`(sig = FDR < 0.05,
          comparison = factor(comparison,
                              c("MHLMB_High vs ref", "HMB_Low vs ref", "HMB_High vs ref"),
                              c("MH/LMB + high PMBS", "HMB + low PMBS", "HMB + high PMBS")))]
pj[, lab := factor(label, levels = rev(sel$label))]

pc4 <- ggplot(pj, aes(HR, lab, colour = group, alpha = sig)) +
  geom_vline(xintercept = 1, linetype = 2, colour = "grey50", linewidth = 0.3) +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.3, orientation = "y") +
  geom_point(size = 0.8) +
  facet_wrap(~comparison, nrow = 1) + scale_x_log10(breaks = c(0.5, 1, 2, 3)) +
  scale_colour_manual(values = sys_cols, name = NULL) +
  scale_alpha_manual(values = c("TRUE" = 1, "FALSE" = 0.3), guide = "none") +
  labs(x = "Hazard ratio vs MH/LMB + low PMBS (95% CI)", y = NULL) +
  th + theme(axis.text.y = element_text(size = 4.5, lineheight = 0.9),
             legend.position = "bottom") +
  guides(colour = guide_legend(nrow = 2))

# ---- 拼图与保存（投稿版 layout A）：a 三栏森林图，b 双带散点，c MBS 构成 ----
f4 <- pc4 / ((pb4 | pa4) + plot_layout(widths = c(1, 1))) +
  plot_layout(heights = c(1.45, 1)) + plot_annotation(tag_levels = "a")
MM <- 1 / 25.4
ggsave(file.path(FIGN, "Fig4_joint.pdf"), f4, width = 183 * MM, height = 215 * MM, device = cairo_pdf)
ggsave(file.path(FIGN, "Fig4_joint.png"), f4, width = 183 * MM, height = 215 * MM, dpi = 600)

SDATA[["Fig4a_forest"]] <- pj[, .(phecode, description, group, comparison, HR, lo, hi, FDR)]
SDATA[["Fig4b_within_band_HRs"]] <- d4[, .(phecode, description, group, HR_mh, FDR_mh, HR_hb, FDR_hb, cls = as.character(cls))]
SDATA[["Fig4c_MBS_composition"]] <- cm

# ---- 源数据：替换 Fig1–4 的工作表，保留 Fig5/6 ----
f <- file.path(OUT, "source_data", "Source_Data.xlsx"); wb <- loadWorkbook(f)
for (n in grep("^Fig[1-4]", names(wb), value = TRUE)) removeWorksheet(wb, n)
for (n in names(SDATA)) { addWorksheet(wb, n); writeData(wb, n, SDATA[[n]]) }
saveWorkbook(wb, f, overwrite = TRUE)
cat("rows Fig1:", nrow(a5), nrow(b5), " Fig4 forest endpoints:", uniqueN(pj$phecode), "\n"); cat("done\n")
})
log_msg("step 10b_natcomms_figures_original_logic.R done in ", round(as.numeric(difftime(Sys.time(), t_step, units = "mins")), 1), " min")

# ============================================================================
# STEP 18  18_competing_risk.R  (competing-risk analysis)
# ============================================================================
Sys.setenv(STEP = "18_competing_risk")
t_step <- Sys.time()
local({
# 18_competing_risk.R —— 死亡作为竞争事件：Fine–Gray 子分布 HR vs 原分析（死亡按删失，即病因别 HR）；MBS 每 1 分
# 为控制计算量，对 12 个代表性终点使用随机 150,000 名参与者子样本（固定种子）
source(HELPER)
library(parallel)
coh <- fread(file.path(DATA, "cohort.csv.gz"), colClasses = list(character = "f.eid"))
dx_first <- fread(file.path(DATA, "dx_first.csv"), colClasses = list(character = c("f.eid", "phecode"))); dx_first[, first_date := as.IDate(first_date)]; setkey(dx_first, phecode)
ex_long <- fread(file.path(DATA, "phecode_exclude_long.csv"), colClasses = "character"); setkey(ex_long, target_phecode)
pc <- fread(file.path(DATA, "phecode_cases_incident100.csv"), colClasses = list(character = "phecode"))
names12 <- c("Renal failure", "Ischemic Heart Disease", "Chronic liver disease and cirrhosis", "Congestive heart failure; nonhypertensive", "Sleep disorders",
             "Gout and other crystal arthropathies", "Cholelithiasis and cholecystitis", "Osteoporosis, osteopenia and pathological fracture", "Other arthropathies",
             "Pneumonia", "Other mental disorder", "Dementias")
pc <- pc[description %in% names12]
b <- copy(coh); for (v in c("Date_of_attending0", "death_date", "censor_date")) b[[v]] <- as.IDate(b[[v]])
b[, landmark := Date_of_attending0 + LAG_DAYS]; b <- b[censor_date > landmark]
keep18 <- intersect(names(b), c("f.eid", "Date_of_attending0", "death_date", "censor_date", "landmark", "Sex", "MBS", COVARS))
b <- b[, ..keep18]
set.seed(SEED); b <- b[sample.int(.N, 150000)]
one <- function(i) {
  p <- pc$phecode[i]; r <- build_riskset(b, p, pc$outcome_sex[i], dx_first, ex_long); d <- r$d
  d[, dth := as.integer(event == 0L & !is.na(death_date) & death_date <= censor_date)]
  d[, st := factor(fifelse(event == 1L, 1L, fifelse(dth == 1L, 2L, 0L)), 0:2, c("cens", "event", "death"))]
  rhs <- paste(c("MBS", r$covs), collapse = " + ")
  cs <- coxph(as.formula(paste("Surv(fu, event) ~", rhs)), d)
  fg <- finegray(Surv(fu, st) ~ ., data = d[, c("fu", "st", "MBS", r$covs), with = FALSE], etype = "event")
  f2 <- coxph(as.formula(paste("Surv(fgstart, fgstop, fgstatus) ~", rhs)), data = fg, weights = fgwt)
  ci <- function(f) c(exp(coef(f)["MBS"]), exp(confint(f)["MBS", ]))
  a <- ci(cs); g <- ci(f2)
  data.table(phecode = p, description = pc$description[i], events = sum(d$event), deaths_before_event = sum(d$dth),
             HR_cause_specific = a[1], cs_lo = a[2], cs_hi = a[3], HR_subdistribution = g[1], fg_lo = g[2], fg_hi = g[3])
}
cl <- makeCluster(min(2L, nrow(pc))); cluster_export(cl, c("b", "pc", "dx_first", "ex_long", "COVARS", "FACTOR_VARS", "build_riskset", "one"))   # finegray 展开耗内存，限制为 2 个 worker
clusterEvalQ(cl, { library(data.table); library(survival) })
R <- rbindlist(parLapply(cl, seq_len(nrow(pc)), function(i) tryCatch(one(i), error = function(e) data.table(phecode = pc$phecode[i], description = paste("ERROR", conditionMessage(e)))))); stopCluster(cl)
fwrite(R, file.path(TAB, "S18_competing_risk_MBS.csv")); print(R)
log_msg("done")
})
log_msg("step 18_competing_risk.R done in ", round(as.numeric(difftime(Sys.time(), t_step, units = "mins")), 1), " min")


# ============================================================================
# STEP 20  20_sensitivity_min_events.R  (Supplementary Table 9)
# ============================================================================
Sys.setenv(STEP = "20_sensitivity_min_events")
t_step <- Sys.time()
local({
# 20_sensitivity_min_events.R —— sensitivity of incremental value to the minimum number of events per cohort
# Reproduces Supplementary Table 9 (S17_sensitivity_min_events.csv)

inc <- fread(file.path(TAB, "S05_incremental_Cindex_all_endpoints.csv"), colClasses = list(character = "phecode"))
inc <- inc[eligible == TRUE]
nri <- fread(file.path(TAB, "S17_calibration_NRI_all_endpoints.csv"), colClasses = list(character = "phecode"))
nri <- nri[, .(phecode, calib_slope_C, NRI, NRI_lo)]
d <- merge(inc, nri, by = "phecode", all.x = TRUE)

rows <- lapply(c(50L, 100L, 200L, 500L), function(k) {
  x <- d[events_early >= k & events_late >= k]
  x[, FDR_sub      := p.adjust(p_LRT_PMBS, "BH")]
  x[, FDR_sub_cont := p.adjust(p_LRT_PMBS_cont, "BH")]
  x[, improved_sub      := dC_CB_lo   > 0 & FDR_sub      < 0.05]
  x[, improved_cont_sub := dC_C2B2_lo > 0 & FDR_sub_cont < 0.05]
  imp <- x[improved_sub == TRUE]
  data.table(
    min_events_each_cohort   = k,
    endpoints                = nrow(x),
    median_dC_vs_MBS         = median(x$dC_CB),
    improved_vs_MBS          = sum(x$improved_sub),
    median_dC_improved       = median(imp$dC_CB),
    improved_vs_continuous   = sum(x$improved_cont_sub),
    median_calib_slope_C     = median(x$calib_slope_C, na.rm = TRUE),
    share_slope_0p8_1p2      = mean(x$calib_slope_C >= 0.8 & x$calib_slope_C <= 1.2, na.rm = TRUE),
    median_NRI_improved      = median(imp$NRI, na.rm = TRUE),
    improved_with_NRI_CI_gt0 = sum(imp$NRI_lo > 0, na.rm = TRUE)
  )
})

res <- rbindlist(rows)
fwrite(res, file.path(TAB, "S17_sensitivity_min_events.csv"))
print(res)
log_msg("done")
})
log_msg("step 20_sensitivity_min_events.R done in ", round(as.numeric(difftime(Sys.time(), t_step, units = "mins")), 1), " min")

# ============================================================================
# STEP 21  21_age_spline_summary.R  (age-spline significant count)
# ============================================================================
Sys.setenv(STEP = "21_age_spline_summary")
t_step <- Sys.time()
local({
# 21_age_spline_summary.R —— count of PheCodes significant with age as a natural cubic spline
# Reproduces the "754 of 1,100" figure cited to Supplementary Table 18

ph <- fread(file.path(TAB, "S03_phewas_all_models.csv"), colClasses = list(character = "phecode"))
x <- ph[model == "continuous_ageSpline"]
res <- data.table(model = "continuous_ageSpline",
                  n_tested = nrow(x),
                  n_significant = sum(x$FDR < 0.05, na.rm = TRUE),
                  n_positive = sum(x$FDR < 0.05 & x$HR > 1, na.rm = TRUE),
                  n_inverse = sum(x$FDR < 0.05 & x$HR < 1, na.rm = TRUE))
fwrite(res, file.path(TAB, "S03_age_spline_significant_count.csv"))
print(res)
log_msg("done")
})
log_msg("step 21_age_spline_summary.R done in ", round(as.numeric(difftime(Sys.time(), t_step, units = "mins")), 1), " min")

# ============================================================================
# STEP 22  supp_fig1_flow.R  (Supplementary Figure 1)
# ============================================================================
Sys.setenv(STEP = "supp_fig1_flow")
t_step <- Sys.time()
local({
# supp_fig1_flow.R —— Supplementary Fig. 1：STROBE 式参与者流程图（发表级）
# 规范：自上而下列出每个阶段的人数且可相加核对（stopifnot）；排除者放侧框并写明原因；包括 landmark 后进入分析的人数；
# 统一框宽、0.35 mm 线宽、Arial 6 pt、直角连接、实心箭头；184 × 100 mm；面板标签小写粗体；脚注放图注。数字全部取自汇总结果表。
library(data.table); library(ggplot2)
ROOT <- PROJ; R <- file.path(ROOT, "04_汇总结果")
f1 <- fread(file.path(R, "S01_flow.csv")); f4 <- fread(file.path(R, "S04_proteomic_flow.csv")); lmk <- fread(file.path(R, "S19_flow_landmark_counts.csv"))
lg <- fread(file.path(R, "S19_flow_landmark_groups.csv"))
n <- function(x) format(x, big.mark = ","); p4 <- function(s) f4[step == s, n]; L <- function(co, v) lmk[cohort == co][[v]]
stopifnot(f1$n[1] - f1$n[2] == f1$n[3], p4("Participants with Olink data") - p4("Excluded: >20% missing proteins") == p4("After proteomic QC"),
          p4("After proteomic QC") - p4("Excluded: incomplete MBS components") == p4("Proteomic analysis cohort"),
          L("PheWAS", "n") - L("PheWAS", "excluded_before_landmark") == L("PheWAS", "at_landmark"), sum(lg$N) == L("PheWAS", "at_landmark"),
          p4("Derivation (Early)") + p4("Validation (Late)") == p4("Proteomic analysis cohort"))
iqr <- paste(sprintf("%.1f", as.numeric(strsplit(L("PheWAS", "followup_IQR"), "–")[[1]])), collapse = "–")
FS <- 6 / .pt; LH <- 2.55; LW <- 0.35
box <- function(id, x, y, w, lab, just = "centre") data.table(id = id, x = x, y = y, w = w, lab = lab, just = just, h = LH * lengths(strsplit(lab, "\n")) + 2.4)
B <- rbindlist(list(
  box("a1", 22, 138, 42, sprintf("UK Biobank participants\n(recruited 2006–2010)\nn = %s", n(f1$n[1]))),
  box("as1", 66, 124, 42, sprintf("Excluded, n = %s\n• At least one MBS component missing\n  (no measurement, diagnosis or\n  treatment)", n(f1$n[2])), "left"),
  box("a2", 22, 110, 42, sprintf("Participants with a complete MBS\nn = %s", n(f1$n[3]))),
  box("as2", 66, 96, 42, sprintf("Excluded before the 1-year landmark,\nn = %s\n• Died, n = %s\n• Lost to follow-up, n = %s", n(L("PheWAS", "excluded_before_landmark")), n(L("PheWAS", "of_which_died")),
                                   n(L("PheWAS", "excluded_before_landmark") - L("PheWAS", "of_which_died"))), "left"),
  box("a3", 22, 80, 42, sprintf("Included in the phenome-wide analysis\nn = %s\nMedian follow-up %.1f years\n(IQR %s)", n(L("PheWAS", "at_landmark")), L("PheWAS", "median_followup_years_after_landmark"), iqr)),
  box("g1", 14, 58, 26, sprintf("MH (MBS 0–1)\nn = %s", n(lg[MBS_group == "MH", N]))),
  box("g2", 43, 58, 26, sprintf("LMB (MBS 2)\nn = %s", n(lg[MBS_group == "LMB", N]))),
  box("g3", 72, 58, 26, sprintf("HMB (MBS 3–5)\nn = %s", n(lg[MBS_group == "HMB", N]))),
  box("b1", 120, 138, 44, sprintf("Participants with Olink Explore\nplasma proteomics (UKB-PPP)\nn = %s; %s proteins", n(p4("Participants with Olink data")), n(p4("Proteins measured")))),
  box("bs1", 164, 123, 38, sprintf("Excluded participants, n = %s\n• >20%% of protein values missing\nExcluded proteins, n = %s\n• >20%% missing values (CTSS,\n  PCOLCE, GLIPR1, NPM1)", n(p4("Excluded: >20% missing proteins")), p4("Proteins excluded (>20% missing)")), "left"),
  box("b2", 120, 108, 44, sprintf("Passed proteomic quality control\nn = %s; %s proteins", n(p4("After proteomic QC")), n(p4("Proteins analysed")))),
  box("bs2", 164, 98, 38, sprintf("Excluded, n = %s\n• Incomplete MBS", n(p4("Excluded: incomplete MBS components"))), "left"),
  box("b3", 120, 88, 44, sprintf("Proteomic analysis cohort\nn = %s", n(p4("Proteomic analysis cohort")))),
  box("d1", 112, 60, 42, sprintf("Derivation cohort\n(earlier recruitment)\nScore development, n = %s\nSurvival analyses*, n = %s", n(p4("Derivation (Early)")), n(L("Early", "at_landmark")))),
  box("d2", 160, 60, 42, sprintf("Validation cohort\n(later recruitment)\nFrozen-model evaluation, n = %s\nSurvival analyses*, n = %s", n(p4("Validation (Late)")), n(L("Late", "at_landmark"))))
))
get1 <- function(i, k) B[B$id == i][[k]]
top <- function(i) get1(i, "y") + get1(i, "h") / 2; bot <- function(i) get1(i, "y") - get1(i, "h") / 2; lft <- function(i) get1(i, "x") - get1(i, "w") / 2
rgt <- function(i) get1(i, "x") + get1(i, "w") / 2
# 不重叠检查
ov <- function(i, j) !(rgt(i) <= lft(j) || rgt(j) <= lft(i) || top(i) <= bot(j) || top(j) <= bot(i))
ids <- B$id; for (i in seq_along(ids)) for (j in seq_along(ids)) if (i < j && ov(ids[i], ids[j])) stop("overlap: ", ids[i], " ", ids[j])
seg <- function(x, y, xe, ye) data.table(x = x, y = y, xe = xe, ye = ye)
yb_a <- (bot("a3") + top("g1")) / 2; yb_b <- (bot("b3") + top("d1")) / 2 - 2
Arw <- rbind(seg(22, bot("a1"), 22, top("a2")), seg(22, bot("a2"), 22, top("a3")),
             seg(120, bot("b1"), 120, top("b2")), seg(120, bot("b2"), 120, top("b3")),
             seg(22, get1("as1", "y"), lft("as1"), get1("as1", "y")), seg(22, get1("as2", "y"), lft("as2"), get1("as2", "y")),
             seg(120, get1("bs1", "y"), lft("bs1"), get1("bs1", "y")), seg(120, get1("bs2", "y"), lft("bs2"), get1("bs2", "y")),
             seg(c(14, 43, 72), yb_a, c(14, 43, 72), top("g1")), seg(c(112, 160), yb_b, c(112, 160), top("d1")))
Lns <- rbind(seg(22, bot("a3"), 22, yb_a), seg(14, yb_a, 72, yb_a), seg(120, bot("b3"), 120, yb_b), seg(112, yb_b, 160, yb_b))
AR <- arrow(length = unit(1.2, "mm"), type = "closed", angle = 25)
pl <- ggplot() +
  geom_segment(data = Lns, aes(x, y, xend = xe, yend = ye), linewidth = LW, lineend = "square") +
  geom_segment(data = Arw, aes(x, y, xend = xe, yend = ye), linewidth = LW, arrow = AR, arrow.fill = "black") +
  geom_rect(data = B, aes(xmin = x - w / 2, xmax = x + w / 2, ymin = y - h / 2, ymax = y + h / 2), fill = "white", colour = "black", linewidth = LW) +
  geom_text(data = B[just == "centre"], aes(x, y, label = lab), size = FS, family = "Arial", lineheight = 1.0) +
  geom_text(data = B[just == "left"], aes(x - w / 2 + 1.5, y, label = lab), size = FS, family = "Arial", lineheight = 1.0, hjust = 0) +
  annotate("text", x = 122, y = (bot("b3") + yb_b) / 2, label = "Split at the median recruitment\ndate (14 February 2009)", size = FS, family = "Arial", hjust = 0, lineheight = 1.0) +
  annotate("text", x = c(1, 91), y = 147, label = c("a", "b"), hjust = 0, fontface = "bold", size = 8 / .pt, family = "Arial") +
  annotate("text", x = c(5, 95), y = 147, label = c("Phenome-wide analysis cohort", "Proteomic cohort"), hjust = 0, fontface = "bold", size = 6.5 / .pt, family = "Arial") +
  scale_x_continuous(limits = c(0, 184), expand = c(0, 0)) + scale_y_continuous(limits = c(50, 150), expand = c(0, 0)) + coord_fixed() + theme_void()
fb <- file.path(ROOT, "01_投稿文件/figures", "Supplementary_Fig1_flow")
ggsave(paste0(fb, ".pdf"), pl, width = 184 / 25.4, height = 100 / 25.4, device = cairo_pdf)
ggsave(paste0(fb, ".png"), pl, width = 184 / 25.4, height = 100 / 25.4, dpi = 600)
ggsave(paste0(fb, ".tif"), pl, width = 184 / 25.4, height = 100 / 25.4, dpi = 600, device = "tiff", compression = "lzw")
writeLines(sprintf("*After the 1-year landmark. Derivation cohort: %d died before the landmark. Validation cohort: %d died and %d were lost to follow-up before the landmark.",
                   L("Early", "excluded_before_landmark"), L("Late", "of_which_died"), L("Late", "excluded_before_landmark") - L("Late", "of_which_died")),
           file.path(ROOT, "04_汇总结果", "SuppFig1_footnote.txt"))
cat("done\n")
})
log_msg("step supp_fig1_flow.R done in ", round(as.numeric(difftime(Sys.time(), t_step, units = "mins")), 1), " min")

# ============================================================================
# DONE
# ============================================================================
sink(file.path(LOG, "ALL_IN_ONE_sessionInfo.txt"))
print(sessionInfo())
sink()
cat("ALL DONE\n")
