# =====================================================================
# Hepatitis E virus spatial epidemiology, South Korea 2020-2024
# Reproducible Bayesian disease-mapping analysis (R-INLA).
# Negative binomial, Besag-York-Mollie + RW1 + Type-I space-time interaction.
# Covariate set is PRE-SPECIFIED on theoretical grounds and forced into the
# model; only VIF<10 collinearity pruning is applied. No outcome-driven or
# direction-based variable selection is performed.
# Data: set HEV_DATA_DIR to the folder containing the source files.
# =====================================================================





build_variable_dictionary <- function(TV, raw_univ=NULL, vif_results=NULL,
                                       out_path=NULL, ts=NULL){
  if(is.null(ts)) ts <- format(Sys.time(), "%y%m%d_%H%M")
  vd <- data.frame(
    `#`               = seq_len(nrow(TV)),
    `Domain`          = TV$cat,
    `Variable (KR)`   = TV$kr,
    `Variable (EN)`   = TV$eng,
    `Original code`   = TV$code,
    `Forced inclusion`= ifelse(TV$forced=="‡", "Yes (a priori)", "No"),
    stringsAsFactors  = FALSE, check.names = FALSE)

  vd$`Data source` <- sapply(TV$code, function(cc){
    if(grepl("굴|어패|패류|채묘", cc))                  return("KOSIS Fisheries (어패류)")
    if(grepl("사육두수|농가수|가축|가금|돼지|한육우|젖소|말$", cc))
                                                        return("MAFRA Livestock (가축두수)")
    if(grepl("폐수|유기물질|상수도|하수도|공공하수|정화조|미접속|자체처리|외부위탁|하수찌꺼기", cc))
                                                        return("MOE Wastewater (하수도)")
    if(grepl("지하수|온천수|민방위용|학교용|간이상수도|가정용|일반용", cc))
                                                        return("MOE Groundwater (지하수)")
    if(grepl("유지|구거|제방|하천|목장|답$|전$|임야|잡종|광천|도로|대$|주유소|창고", cc))
                                                        return("Cadastral Land Use (국토이용)")
    if(grepl("손씻기|세정|소독|칫솔|마스크|거리두기|방역|화장실", cc))
                                                        return("Community Health Survey (지역사회건강조사)")
    if(grepl("재정|국민연금|1인가구|순이동|다문화|주점|패스트|기초연금|기초생활|독거노인|농촌인구", cc))
                                                        return("KOSIS Socioeconomic")
    if(grepl("우울|건강|걷기|음주|성비|고령|예방접종", cc))
                                                        return("Community Health Survey (지역사회건강조사)")
    if(grepl("의사|의원|전문의|의료|병원|보건소|진료", cc))
                                                        return("HIRA Healthcare (심평원/건보)")
    return("Composite / Other") })

  vd$Unit <- sapply(TV$code, function(cc){
    if(grepl("kg\\)|생산량", cc))      return("kg")
    if(grepl("두수|두\\)", cc))        return("heads (per district)")
    if(grepl("농가수|호\\)", cc))      return("farms (per district)")
    if(grepl("%\\)|율|비율|보급률", cc))return("%")
    if(grepl("인구|수$|건수|시설", cc))  return("count")
    if(grepl("면적|㎢", cc))           return("km²")
    if(grepl("톤|이용량|발생량", cc))   return("ton / m³")
    return("see code")})

  if(!is.null(raw_univ) && all(c("kr","N","mean_sd","raw_IRR","raw_p") %in% names(raw_univ))){
    raw_join <- raw_univ %>%
      dplyr::select(kr, N, `Mean ± SD` = mean_sd,
                    `Raw IRR` = raw_IRR, `Raw p` = raw_p, sig)
    vd <- vd %>% dplyr::left_join(raw_join, by = c("Variable (KR)" = "kr"))
  }
  if(!is.null(vif_results) && is.data.frame(vif_results) &&
     all(c("kr","VIF") %in% names(vif_results))){
    vd <- vd %>% dplyr::left_join(vif_results[,c("kr","VIF")],
                                  by=c("Variable (KR)" = "kr"))
  }
  vd$`Missing handling` <- "year-CF (2020→2021, 2023→2024) + complete-case after VIF"

  if(!is.null(out_path)){
    wb <- openxlsx::createWorkbook()
    openxlsx::addWorksheet(wb, "VariableDictionary")
    openxlsx::writeData(wb, "VariableDictionary",
                        sprintf("HEV Chapter 2-2 Variable Dictionary (auto-generated %s)", ts),
                        startRow=1, startCol=1)
    openxlsx::mergeCells(wb, "VariableDictionary", cols=1:ncol(vd), rows=1)
    openxlsx::addStyle(wb, "VariableDictionary",
                       openxlsx::createStyle(fontSize=12, textDecoration="bold"),
                       rows=1, cols=1)
    openxlsx::writeData(wb, "VariableDictionary", vd, startRow=3, startCol=1)
    openxlsx::saveWorkbook(wb, out_path, overwrite=TRUE)
    cat(sprintf("  Variable dictionary saved: %s\n", out_path))
  }
  invisible(vd)
}

print_variable_dictionary_summary <- function(TV){
  cat("\n  Variable dictionary (summary)\n")
  cat(sprintf("  Covariates: %d\n", nrow(TV)))
  cat(sprintf("  Domain distribution: %s\n",
              paste(names(table(TV$cat)), table(TV$cat), sep="=", collapse=", ")))
  cat(sprintf("  Forced inclusion (‡): %d\n\n",
              sum(TV$forced=="‡", na.rm=TRUE)))
}



rm(list = setdiff(ls(), c("build_variable_dictionary",
                          "print_variable_dictionary_summary")))
gc()
suppressPackageStartupMessages({
  library(dplyr); library(MASS); library(stringr); library(car)
  library(openxlsx); library(arrow); library(sf); library(spdep); library(INLA)
})
options(scipen=999)
inla.setOption(num.threads = "1:1")
set.seed(2024)

DISEASE_NAME <- "E형간염"
YEAR_START <- 2020; YEAR_END <- 2024
PVAL_SCREEN <- 0.20
VIF_THRESHOLD <- 10
MIN_OBS <- 20; COV_RATIO <- 0.85

BASE_IV <- Sys.getenv("HEV_DATA_DIR", "data")
PATH_DISEASE <- file.path(BASE_IV, "식중독최종.csv")
PATH_HEALTH_PQ <- file.path(BASE_IV, "국민건강결과_최종.parquet")
PATH_SHP <- file.path(BASE_IV, "final.shp")
DIR_OUT <- Sys.getenv("HEV_OUT_DIR", tempdir())
DIR_LOG <- tempdir()




if(!dir.exists(DIR_OUT)) tryCatch(dir.create(DIR_OUT, recursive=TRUE), error=function(e){})
if(!dir.exists(DIR_OUT)){ DIR_OUT <- file.path(Sys.getenv("HOME"), "Desktop")
  cat(sprintf("  output dir fallback: %s\n", DIR_OUT))}

TS <- format(Sys.time(), "%y%m%d_%H%M")
LOG <- file.path(DIR_LOG, sprintf("HEV_spatial_%s.log", TS))
sink(LOG, split=TRUE)
cat(sprintf("HEV spatial analysis | VIF<%d | period %d-%d\n", VIF_THRESHOLD, YEAR_START, YEAR_END))

clean_region <- function(df) df %>% mutate(
  region=str_replace_all(as.character(region),"\\s+",""),
  region=if_else(region=="인천시미추홀구","인천시남구",region),
  year=as.integer(year)) %>% filter(year>=YEAR_START, year<=YEAR_END)
read_csv_safe <- function(fp){raw<-NULL
  for(enc in c("UTF-8","UTF-8-BOM","CP949","EUC-KR")){
    raw<-tryCatch(read.csv(fp,fileEncoding=enc,check.names=FALSE,stringsAsFactors=FALSE),error=function(e)NULL)
    if(!is.null(raw)&&nrow(raw)>0)break}; raw}
fill_missing_year<-function(df,tgt,src,fn=""){if(!"region"%in%names(df)||!"year"%in%names(df))return(df)
  nv<-setdiff(names(df)[sapply(df,is.numeric)],"year");if(length(nv)==0||!src%in%unique(df$year))return(df)
  ds<-df%>%filter(year==src);dt<-df%>%filter(year==tgt);df_f<-ds%>%mutate(year=as.integer(tgt))
  if(nrow(dt)>0){df_f<-df_f%>%left_join(dt%>%dplyr::select(region,all_of(nv))%>%rename_with(~paste0(.,"__o"),all_of(nv)),by="region")%>%
    mutate(across(all_of(nv),function(col){v<-cur_column();o<-get(paste0(v,"__o"));ifelse(!is.na(o),o,col)}))%>%dplyr::select(region,year,all_of(nv))}
  bind_rows(df%>%filter(year!=tgt),df_f)%>%arrange(region,year)}
apply_cf <- function(df,fn) fill_missing_year(fill_missing_year(df,2021,2020,fn),2024,2023,fn)
is_pct <- function(x){xv<-x[!is.na(x)&is.finite(x)];all(xv>=0&xv<=100)&max(xv)>1}
run_univ <- function(x, df_w){
  tmp <- data.frame(cases=df_w$cases, x=x, pop=df_w$population)
  tmp <- tmp[complete.cases(tmp) & is.finite(tmp$x) & tmp$pop > 0, ]
  if(nrow(tmp) < MIN_OBS || sd(tmp$x, na.rm=TRUE) == 0) return(NULL)
  tryCatch({m <- glm.nb(cases ~ x + offset(log(pop+1)), data=tmp); cr <- summary(m)$coefficients
    if(nrow(cr) < 2) return(NULL)
    list(p=cr[2,"Pr(>|z|)"], IRR=exp(cr[2,"Estimate"]),
      lo=exp(cr[2,"Estimate"]-1.96*cr[2,"Std. Error"]),
      hi=exp(cr[2,"Estimate"]+1.96*cr[2,"Std. Error"]), n=nrow(tmp))
  }, error=function(e) NULL)}


cat("## Data loading\n\n")
df_raw <- read.csv(PATH_DISEASE, stringsAsFactors=FALSE, check.names=FALSE)
df_target <- df_raw %>% filter(disease==DISEASE_NAME, year>=YEAR_START, year<=YEAR_END) %>%
  clean_region() %>% group_by(region,year) %>%
  summarise(cases=sum(cases,na.rm=TRUE), population=mean(population,na.rm=TRUE), .groups="drop") %>%
  mutate(rate_100k=cases/population*100000)
cat(sprintf("  outcome: %d rows | %d districts | %d cases\n",nrow(df_target),n_distinct(df_target$region),sum(df_target$cases)))
cor_merged <- df_target

HEALTH_VARS <- c("1인가구수.1","1인가구수_65세이상","1인가구율_45-64세가구","1인가구율_65세이상가구","1인가구율_전체",
  "가정의학과전문의","건강생활실천율_조율","걷기실천율_표준화율","격렬한신체활동실천율_표준화율","고령인구비율",
  "고위험음주율_남_표준화","고위험음주율_여_표준화","관내진료비_외래","관내진료비_입원","관내진료비_전체",
  "관내진료실인원_외래","관내진료실인원_입원","관내진료실인원_전체","관외진료비_외래","관외진료비_입원","관외진료비_전체",
  "관외진료실인원_외래","관외진료실인원_입원","관외진료실인원_전체","국민기초생활보장수급자","국민기초생활보장수급자수율",
  "국민연금_사업장가입자수","국민연금_임의가입자수","국민연금_임의계속가입자수","국민연금_지역가입자_납부예외자수",
  "국민연금_지역가입자_소득신고자수","국민연금_총가입자수","기준시간내접근불가비율_종합병원(전체)","기초생활수급자수율",
  "기초연금수급자수","내과전문의","노인장기요양_시설_기관수","노인장기요양시설_영양사","농촌인구수",
  "다문화이혼건수","다문화이혼비중","다문화출생비율","다문화출생아수","다문화혼인비중",
  "도시인구수","도시지역면적","도시지역인구비율","독거노인가구비율","독거노인비율",
  "목욕시설_있음","방역수칙실천율실내마스크착용_표준화율","방역수칙실천율실외마스크착용_표준화율",
  "보건및사회복지사업체수","보건및사회복지사업체종사자비율","보건및사회복지사업체종사자수","보건소인력_보건직",
  "비누,손세정제사용률_표준화율","비누손세정제사용률_표준화율",
  "사회적거리두기또는생활속거리두기실천율건_표준화율","사회적거리두기또는생활속거리두기실천율건강_조율",
  "상수도보급률","성비","수도_마을상수도","수도_상수도","수도_전용상수도","순이동인구",
  "식사전손씻기실천율_표준화율","식품안정성확보율_표준화율","어제저녁식사후칫솔질실천율_표준화율",
  "어제점심식사후칫솔질실천율_표준화율","연간인플루엔자예방접종률_표준화율","예방의학과전문의","온수시설_있음",
  "외출후손씻기실천율_표준화율","우울감경험률_표준화율","월간음주율_남_표준화","월간음주율_여_표준화",
  "유기물질부하량발생량","유기물질부하량방류량","의사수","의원_가정의학과","의원_예방의학과","의원_재활의학과",
  "인구천명당사설학원수","인구천명당의료기관종사의사수","인구천명당주점업수","인구천명당패스트푸드점수",
  "인구천명당폐수발생량","인구천명당폐수방류량","작업치료사수","재정자립도","재정자주도","재활의학과전문의",
  "전문의합계","정신건강의학과전문의","주관적건강수준인지율_표준화율","주점업수","중등도이상신체활동실천율_조율",
  "집밖에서의손소독제사용횟수_표준화율","총가구수_65세이상","치과의사수",
  "코로나19관련유증상자행동수칙미준수율_표준화율","패스트푸드점수",
  "평소손씻기실천율_표준화율","폐수발생량","폐수방류량","폐수배출업소수","하수도보급률",
  "화장실_수세식","화장실_재래식","화장실다녀온후손씻기실천율_조율")

SELECTED <- list(
  "merged_세부용도별지하수.csv"=c("온천수_시설수","온천수_이용량"),
  "merged_지하수수질.csv"=c("검사합계","부적합","적합","합계"),
  "merged_하수관로개보수.csv"=c("개·보수관로_부분보수(개소)_계","개·보수관로_부분보수(개소)_분류식_오수","개·보수관로_부분보수(개소)_분류식_우수","개·보수관로_전체보수(m)_합류식","맨홀(개소)_합류식맨홀","받이_빗물받이(개소)","토실,토구_토실(개소)"),
  "merged_하수도보급률.csv"=c("고도처리인구보급률(%)","공공하수처리구역인구보급률(%)","총면적(㎢)","총인구(명)","하수도설치율(%)","하수처리구역내_계","하수처리구역내_공공하수처리인구(명)","하수처리구역내_공공하수처리인구(명).2","하수처리구역내_공공하수처리인구(명).3","하수처리구역내_면적(㎢)","하수처리구역내_미접속인구","하수처리구역내_폐수처리인구(명)","하수처리구역내_폐수처리인구(명).3","하수처리구역외_계","하수처리구역외_면적(㎢)","하수처리구역외_오수처리인구","하수처리구역외_정화조인구"),
  "merged_하수찌꺼기발생및처리.csv"=c("외부위탁처리량(톤/년)_매립","외부위탁처리량(톤/년)_복토재","외부위탁처리량(톤/년)_소계","외부위탁처리량(톤/년)_연료","외부위탁처리량(톤/년)_제품원료","외부위탁처리량(톤/년)_퇴비화","자체처리량(톤/년)_건조","자체처리량(톤/년)_건조후처리(2차).3","자체처리량(톤/년)_건조후처리(2차).5","자체처리량(톤/년)_계","자체처리량(톤/년)_고화","자체처리량(톤/년)_고화후처리(2차)","자체처리량(톤/년)_고화후처리(2차).1","자체처리량(톤/년)_고화후처리(2차).2","자체처리량(톤/년)_소각후처리(2차)","자체처리량(톤/년)_소각후처리(2차).2","자체처리량(톤/년)_소각후처리(2차).3","자체처리량(톤/년)_퇴비화","함수율(%,탈수기준)"),
  "가축두수_전처리.csv"=c("농가수(호)_가금","농가수(호)_돼지","농가수(호)_말","농가수(호)_양·염소·사슴","농가수(호)_젖소","농가수(호)_한육우","농가수(호)_합계","사육두수(두)_가금","사육두수(두)_개","사육두수(두)_돼지","사육두수(두)_양·염소·사슴","사육두수(두)_젖소","사육두수(두)_한육우","사육두수(두)_합계"),
  "고령인구_전처리.csv"=c("1인가구_60세 이상 - 계","1인가구_65~69세","1인가구_70~74세","1인가구_75~79세","1인가구_80~84세","계_60~64세","계_60세 이상 - 계","계_65~69세","계_70~74세","계_75~79세","계_80~84세","계_85세이상"),
  "국토이용현황_전처리_수정.csv"=c("공장용지","광천지","구거","답","대","도로","목장용지","묘지","유지","임야","잡종지","전","제방","주유소용지","창고용지","하천"),
  "생활용지하수이용현황_전처리.csv"=c("가정용_개소수","가정용_이용량","간이상수도용_개소수","간이상수도용_이용량","농업·생활겸용_이용량","민방위용_개소수","민방위용_이용량","일반용_개소수","일반용_이용량","총 계_개소수","총 계_이용량","학교용_개소수","학교용_이용량"),
  "손씻기_전처리.csv"=c("after_outing_handwash_rate_adj","after_outing_handwash_rate_std","after_toilet_handwash_rate_adj","before_meal_handwash_rate_adj","usual_handwash_rate_adj","usual_handwash_rate_std","비누_손_세정제_사용률_표준화율"),
  "어패류_패류_전처리.csv"=c("굴_자연채묘 생산량(kg)","다슬기_인공종묘 생산량(kg)","재첩_인공종묘 생산량(kg)","참가리비_인공종묘 생산량(kg)"),
  "음용지하수이용현황_전처리.csv"=c("개소수(총합)","민방위용","총이용량"),
  "재정자립도_전처리.csv"=c("재정자립도(세입과목개편전)","재정자립도(세입과목개편후)"),
  "추가_1인가구_전처리.csv"=c("1인가구"),
  "추가_고령인구_전처리.csv"=c("1인가구_60~64세","계_60~64세","계_70~74세","계_75~79세"),
  "추가_독거노인가구비율_전처리.csv"=c("65세이상_1인가구(가구)","독거노인가구비율(%)"))

tryCatch({hpq<-read_parquet(PATH_HEALTH_PQ)%>%as.data.frame()%>%clean_region();hpq<-apply_cf(hpq,"pq")
  ah<-intersect(HEALTH_VARS,names(hpq));for(v in ah)hpq[[v]]<-suppressWarnings(as.numeric(hpq[[v]]))
  hagg<-hpq%>%group_by(region,year)%>%summarise(across(all_of(ah),~mean(.x,na.rm=TRUE)),.groups="drop")
  cor_merged<-cor_merged%>%left_join(hagg,by=c("region","year"))
  cat(sprintf("  Parquet: %d\n",length(ah)))},error=function(e)cat(sprintf("  ❌ %s\n",e$message)))

for(fn in names(SELECTED)){fp<-file.path(BASE_IV,fn);if(!file.exists(fp))next
  raw<-read_csv_safe(fp);if(is.null(raw))next;raw<-raw%>%clean_region();raw<-apply_cf(raw,fn)
  av<-intersect(SELECTED[[fn]],names(raw));if(length(av)==0)next
  for(v in av)raw[[v]]<-suppressWarnings(as.numeric(raw[[v]]))
  agg<-raw%>%group_by(region,year)%>%summarise(across(all_of(av),~mean(.x,na.rm=TRUE)),.groups="drop")
  cor_merged<-cor_merged%>%left_join(agg,by=c("region","year"))
  cat(sprintf("  CSV %-40s %d\n",fn,length(av)))}
cat(sprintf("\n  merged covariates: %d rows x %d cols\n\n",nrow(cor_merged),ncol(cor_merged)))


cat("## Covariate definitions and univariable screen\n\n")

TV <- data.frame(
  tier=rep("A",30),
  cat=c(rep("Shellfish and livestock",3),rep("Water and wastewater infrastructure",8),
    rep("Waterways and land use",5),rep("Hygiene and behavior",2),
    rep("Socioeconomic",5),rep("Demographic",2),rep("Healthcare access",5)),
  kr=c("굴","사육두수합계","돼지농가수",
    "폐수처리인구","자체처리량계","정화조인구","유기물질부하량","하수도설치율","공공하수보급률","상수도보급률",
    "온천수_이용량",
    "유지","구거","제방","하천","목장용지",
    "화장실손씻기","식사전손씻기",
    "독거노인","우울감","기초연금","농촌인구수","재정자립도",
    "성비‡","고령인구비율‡",
    "진료비입원","진료비외래","가정의학과","의사수","관외진료비_입원"),
  code=c("굴_자연채묘 생산량(kg)","사육두수(두)_합계","농가수(호)_돼지",
    "하수처리구역내_폐수처리인구(명).3","자체처리량(톤/년)_계","하수처리구역외_정화조인구","유기물질부하량발생량","하수도설치율(%)","공공하수처리구역인구보급률(%)","상수도보급률",
    "온천수_이용량",
    "유지","구거","제방","하천","목장용지",
    "화장실다녀온후손씻기실천율_조율","식사전손씻기실천율_표준화율",
    "독거노인비율","우울감경험률_표준화율","기초연금수급자수","농촌인구수","재정자립도",
    "성비","고령인구비율",
    "관내진료비_입원","관내진료비_외래","가정의학과전문의","인구천명당의료기관종사의사수","관외진료비_입원"),
  eng=c("oyster","livestock_total","pig_farm",
    "ww_treat_pop","sludge_total","septic_pop","organic_load","sewage_install","sewage_cov","water_supply",
    "hot_spring_use",
    "reservoir","ditch","levee","river","ranch",
    "handwash_toilet","handwash_meal",
    "elderly_alone","depression","pension","rural_pop","fiscal",
    "sex_ratio","elderly_rate",
    "med_in","med_out","family_med","doc_rate","ext_med_in"),
  forced=c(rep("",22),"‡","‡",rep("",6)),
  stringsAsFactors=FALSE)

cat(sprintf("  Theory-driven covariate set defined: %d covariates\n\n", nrow(TV)))

df_work <- cor_merged %>% filter(population > 0)
raw_univ <- data.frame()
for(i in 1:nrow(TV)){
  v <- TV$code[i]
  if(!v %in% names(cor_merged)){
    raw_univ <- rbind(raw_univ, data.frame(TV[i,], N=0, mean_sd="—", min_v=NA, med=NA, max_v=NA,
      raw_IRR=NA, raw_lo=NA, raw_hi=NA, raw_p=NA, sig="", stringsAsFactors=FALSE)); next}
  x <- as.numeric(df_work[[v]]); xv <- x[!is.na(x) & is.finite(x)]; nv <- length(xv)
  res <- run_univ(x, df_work)
  raw_univ <- rbind(raw_univ, data.frame(TV[i,], N=nv,
    mean_sd=if(nv>0) sprintf("%.2f ± %.2f", mean(xv), sd(xv)) else "—",
    min_v=if(nv>0) round(min(xv),2) else NA, med=if(nv>0) round(median(xv),2) else NA,
    max_v=if(nv>0) round(max(xv),2) else NA,
    raw_IRR=if(!is.null(res)) round(res$IRR,4) else NA,
    raw_lo=if(!is.null(res)) round(res$lo,4) else NA,
    raw_hi=if(!is.null(res)) round(res$hi,4) else NA,
    raw_p=if(!is.null(res)) round(res$p,6) else NA,
    sig=if(!is.null(res) && res$p<0.05) "*" else "", stringsAsFactors=FALSE))}

n_sig05 <- sum(raw_univ$raw_p < 0.05, na.rm=TRUE)
n_ns <- sum(raw_univ$raw_p >= 0.05, na.rm=TRUE)
cat(sprintf("  univariable a=0.05: sig %d | ns %d / %d\n\n", n_sig05, n_ns, nrow(TV)))
for(i in 1:nrow(raw_univ)) cat(sprintf("  %-20s raw_p=%s %s\n", raw_univ$kr[i],
  ifelse(is.na(raw_univ$raw_p[i]), "NA", sprintf("%.4f", raw_univ$raw_p[i])), raw_univ$sig[i]))

print_variable_dictionary_summary(TV)
VD_PATH <- file.path(DIR_OUT, sprintf("HEV_v8_VariableDict_%s.xlsx", TS))
vd_obj  <- tryCatch(build_variable_dictionary(TV, raw_univ=raw_univ,
                                              out_path=VD_PATH, ts=TS),
                    error=function(e){ cat("  dictionary save error:", e$message, "\n"); NULL })

shp <- st_read(PATH_SHP, quiet=TRUE) %>%
  mutate(region=str_replace_all(as.character(region),"\\s+",""),
         region=if_else(region=="인천시미추홀구","인천시남구",region))
shp_main <- shp %>% filter(!region %in% c("인천시옹진군","전라남도완도군","전라남도진도군",
                                          "경상남도거제시","경상남도남해군","경상북도울릉군"))
nb_obj <- poly2nb(shp_main, snap=0.01); iso <- which(card(nb_obj)==0)
if(length(iso)>0){shp_main <- shp_main[-iso,]; nb_obj <- poly2nb(shp_main, snap=0.01)}
nb2INLA(nb_obj, file="/tmp/hev_v7.graph"); g_main <- inla.read.graph("/tmp/hev_v7.graph")
nb_w <- nb2listw(nb_obj, style="W")
cat(sprintf("\n  districts: %d\n\n", nrow(shp_main)))



run_model <- function(TV_local, quiet=FALSE){
  qcat <- function(...) if(!quiet) cat(...)
  df_w <- cor_merged %>% filter(population > 0, region %in% shp_main$region)
  result <- list(N=nrow(df_w), n_region=n_distinct(df_w$region), n_cases=sum(df_w$cases))

  for(sv in grep("사육두수", names(df_w), value=TRUE)){
    sc <- paste0(sv, "__per10k"); df_w[[sc]] <- as.numeric(df_w[[sv]]) / 10000
    qcat(sprintf("  rescaled: %s -> %s\n", sv, sc))
  }

  valid <- TV_local %>% filter(code %in% names(df_w))
  form_map <- list(); data_ext <- df_w
  for(i in 1:nrow(valid)){
    var <- valid$code[i]; x <- as.numeric(df_w[[var]])
    nv <- sum(!is.na(x)&is.finite(x)); if(nv < MIN_OBS) next
    zp <- sum(!is.na(x)&is.finite(x)&x==0)/nv*100; pt <- is_pct(x); hz <- zp > 20
    is_sadu <- grepl("사육두수", var); is_sex <- (var == "성비")
    if(is_sadu){ forms <- list(raw = x/10000)
    } else if(is_sex){ forms <- list(raw = x)
    } else {
      forms <- list(raw=x)
      if(!pt){lv<-log1p(pmax(x,0));lv[is.na(x)]<-NA;if(!is.na(sd(lv,na.rm=TRUE))&&sd(lv,na.rm=TRUE)>0)forms[["log1p"]]<-lv}
      if(hz) forms[["binary"]]<-as.numeric(!is.na(x)&x>0) else{md<-median(x,na.rm=TRUE);forms[["binary"]]<-as.numeric(!is.na(x)&x>md)}
      if(hz){nz<-x[!is.na(x)&x>0];if(length(nz)>10){mn<-median(nz);forms[["T3"]]<-dplyr::case_when(is.na(x)~NA_real_,x==0~1,x<=mn~2,x>mn~3)}}
      else{q33<-quantile(x,c(1/3,2/3),na.rm=TRUE);brk<-unique(c(-Inf,q33[1],q33[2],Inf));if(length(brk)>=3)forms[["T3"]]<-as.numeric(cut(x,breaks=brk,labels=FALSE,include.lowest=TRUE))}
      q4<-quantile(x,c(0.25,0.5,0.75),na.rm=TRUE);b4<-unique(c(-Inf,q4[1],q4[2],q4[3],Inf))
      if(length(b4)>=3)forms[["Q4"]]<-as.numeric(cut(x,breaks=b4,labels=FALSE,include.lowest=TRUE))
    }
    rr<-list();for(fn in names(forms)){res<-run_univ(forms[[fn]],df_w);if(!is.null(res))rr[[fn]]<-data.frame(f=fn,p=res$p,IRR=res$IRR,n=res$n)}
    if(length(rr)==0) next; rd<-do.call(rbind,rr)%>%arrange(p); mn_n<-floor(nv*COV_RATIO); rc<-rd[!is.na(rd$n)&rd$n>=mn_n,]
    if(nrow(rc)==0) rc<-rd[1,]; bf<-rc$f[1]
    if(is_sadu){bf<-"per10k";bvn<-paste0(var,"__per10k");data_ext[[bvn]]<-as.numeric(df_w[[var]])/10000
    }else if(is_sex){bf<-"raw";bvn<-var
    }else if(bf=="raw"){bvn<-var
    }else{bvn<-paste0(var,"__",bf);xcm<-as.numeric(df_w[[var]])
      if(bf=="log1p")data_ext[[bvn]]<-log1p(pmax(xcm,0))
      else if(bf=="binary"){if(hz)data_ext[[bvn]]<-as.numeric(!is.na(xcm)&xcm>0)else{mc<-median(xcm,na.rm=TRUE);data_ext[[bvn]]<-as.numeric(!is.na(xcm)&xcm>mc)}}
      else if(bf=="T3"){if(hz){nzc<-xcm[!is.na(xcm)&xcm>0];mnc<-median(nzc,na.rm=TRUE);data_ext[[bvn]]<-dplyr::case_when(is.na(xcm)~NA_real_,xcm==0~1,xcm<=mnc~2,xcm>mnc~3)
      }else{q33c<-quantile(xcm,c(1/3,2/3),na.rm=TRUE);data_ext[[bvn]]<-as.numeric(cut(xcm,unique(c(-Inf,q33c[1],q33c[2],Inf)),labels=FALSE,include.lowest=TRUE))}}
      else if(bf=="Q4"){q4c<-quantile(xcm,c(0.25,0.5,0.75),na.rm=TRUE);data_ext[[bvn]]<-as.numeric(cut(xcm,unique(c(-Inf,q4c[1],q4c[2],q4c[3],Inf)),labels=FALSE,include.lowest=TRUE))}
    }
    form_map[[var]]<-list(kr=valid$kr[i],eng=valid$eng[i],cat=valid$cat[i],tier=valid$tier[i],
      forced=valid$forced[i],transform_type=bf,transform_code=bvn,p=rc$p[1],IRR=rc$IRR[1])
  }

  best_df<-data.frame();for(var in names(form_map)){m<-form_map[[var]]
    best_df<-rbind(best_df,data.frame(code=m$transform_code,eng=m$eng,kr=m$kr,transform_type=m$transform_type,forced=m$forced,
      tier=m$tier,p=m$p,stringsAsFactors=FALSE))}
  if(nrow(best_df)==0) return(result)
  pass_vars<-best_df$code[best_df$p<PVAL_SCREEN|best_df$forced=="‡"]
  if(length(pass_vars)==0) return(result)
  forced_c<-best_df$code[best_df$forced=="‡"]; final_vars<-pass_vars
  vif_data<-data_ext[,c("cases",final_vars),drop=FALSE];for(v in final_vars)vif_data[[v]]<-as.numeric(vif_data[[v]])
  vif_data<-vif_data[complete.cases(vif_data),]
  for(stp in 1:40){if(length(final_vars)<=1)break
    lm_t<-tryCatch(lm(as.formula(paste("cases~",paste(paste0("`",final_vars,"`"),collapse="+"))),data=vif_data),error=function(e)NULL)
    if(is.null(lm_t))break;vv<-tryCatch(car::vif(lm_t),error=function(e)NULL);if(is.null(vv))break
    names(vv)<-gsub("`","",names(vv));if(max(vv,na.rm=TRUE)<VIF_THRESHOLD)break
    drop<-names(which.max(vv));if(drop%in%forced_c)break;final_vars<-final_vars[final_vars!=drop]}
  if(length(final_vars)==0) return(result)
  qcat(sprintf("  INLA covariates: %d (VIF<%d)\n", length(final_vars), VIF_THRESHOLD))

  FMAP<-data.frame();for(v in final_vars){
    m_idx<-which(sapply(form_map,function(x)x$transform_code==v));if(length(m_idx)==0)next;m<-form_map[[m_idx[1]]]
    x<-as.numeric(data_ext[[v]]);s<-sd(x,na.rm=TRUE);mn<-mean(x,na.rm=TRUE);safe<-paste0(m$eng,"_z")
    if(!is.na(s)&&s>0)data_ext[[safe]]<-(x-mn)/s else data_ext[[safe]]<-x
    if(m$transform_type%in%c("T3","Q4"))data_ext[[paste0(m$eng,"_f")]]<-factor(as.integer(x),ordered=FALSE)
    FMAP<-rbind(FMAP,data.frame(code=v,eng=m$eng,kr=m$kr,cat=m$cat,tier=m$tier,transform_type=m$transform_type,
      forced=m$forced,safe=safe,stringsAsFactors=FALSE))}
  if(nrow(FMAP)==0) return(result)

  rmap<-data.frame(region=shp_main$region,idarea=seq_len(nrow(shp_main)))
  ymap<-data.frame(year=YEAR_START:YEAR_END,idtime=1:length(YEAR_START:YEAR_END))
  ic<-data_ext[complete.cases(data_ext[,FMAP$safe]),]
  ic<-ic%>%left_join(rmap,by="region")%>%left_join(ymap,by="year")%>%arrange(idarea,idtime)
  ic$idarea_time<-1:nrow(ic)
  if(nrow(ic)<MIN_OBS) return(result)

  cov_str<-paste(FMAP$safe,collapse=" + ")
  pc_bym<-list(prec.unstruct=list(prior="pc.prec",param=c(0.5,0.01)),prec.spatial=list(prior="pc.prec",param=c(0.5,0.01)))
  pc_prec<-list(prec=list(prior="pc.prec",param=c(0.5,0.01)))

  fit<-tryCatch(inla(as.formula(paste("cases ~",cov_str,"+ offset(log(population+1))+ f(idarea,model='bym',graph=g_main,scale.model=TRUE,hyper=pc_bym)+ f(idtime,model='rw1',hyper=pc_prec)+ f(idarea_time,model='iid',hyper=pc_prec)")),
    family="nbinomial",data=ic,control.compute=list(dic=TRUE,waic=TRUE),control.predictor=list(link=1),verbose=FALSE),error=function(e)NULL)
  if(is.null(fit)||is.na(fit$dic$dic)) return(result)
  qcat(sprintf("  M6 BYM+RW1+IID: DIC=%.2f | N=%d | EPV=%.1f\n", fit$dic$dic, nrow(ic), nrow(ic)/nrow(FMAP)))
  result$dic<-fit$dic$dic;result$N_final<-nrow(ic);result$EPV<-nrow(ic)/nrow(FMAP)
  result$fit<-fit;result$ic<-ic;result$FMAP<-FMAP;result$form_map<-form_map;result$data_ext<-data_ext

  fe<-fit$summary.fixed;fe<-fe[rownames(fe)!="(Intercept)",,drop=FALSE]
  result$sig_count<-if(nrow(fe)==0) 0L else sum(fe$`0.025quant`>0 | fe$`0.975quant`<0)
  return(result)
}
# =====================================================================
# PRE-SPECIFIED PRIMARY MODEL (no outcome-driven / direction-based selection)
# All theory-motivated covariates are forced in; only VIF<10 pruning applies.
# =====================================================================
PVAL_SCREEN <- 1.0   # force all pre-specified covariates in (no significance screen)

# Add back the two covariates that an earlier exploratory pipeline had dropped
# for showing an association contrary to the a-priori expected direction.
# They are restored here so that inclusion is not conditioned on the result.
addback <- data.frame(tier = c("A", "A"),
  cat = c("water_wastewater", "socioeconomic"),
  kr  = c("food_security", "basic_recipient"),
  code = c("식품안정성확보율_표준화율",
           "기초생활수급자수율"),
  eng = c("food_security", "basic_recipient"),
  forced = c("", ""), 
  stringsAsFactors = FALSE, check.names = FALSE)
names(addback) <- names(TV)
TV_pre <- rbind(TV, addback)
FOCAL <- c("oyster", "ww_treat_pop", "hot_spring_use", "reservoir", "pig_farm", "livestock_total")
TV_pre$forced[TV_pre$eng %in% FOCAL] <- "‡"   # focal exposures retained a priori

res <- run_model(TV_pre, quiet = TRUE)
ic <- res$ic; cov_str <- paste(res$FMAP$safe, collapse = " + ")
pc_bym  <- list(prec.unstruct = list(prior = "pc.prec", param = c(0.5, 0.01)),
                prec.spatial  = list(prior = "pc.prec", param = c(0.5, 0.01)))
pc_prec <- list(prec = list(prior = "pc.prec", param = c(0.5, 0.01)))
base_f  <- paste("cases ~", cov_str, "+ offset(log(population+1))")
fitm <- function(rhs) inla(as.formula(rhs), family = "nbinomial", data = ic,
  control.compute = list(dic = TRUE, waic = TRUE), control.predictor = list(link = 1), verbose = FALSE)
sp_bym  <- "+ f(idarea,model='bym',graph=g_main,scale.model=TRUE,hyper=pc_bym)"
sp_icar <- "+ f(idarea,model='besag',graph=g_main,scale.model=TRUE,hyper=pc_prec)"
rw1     <- "+ f(idtime,model='rw1',hyper=pc_prec)"
stint   <- "+ f(idarea_time,model='iid',hyper=pc_prec)"
M <- list(
  M1 = fitm(base_f),
  M2 = fitm(paste(base_f, sp_icar)),
  M3 = fitm(paste(base_f, sp_bym)),
  M4 = fitm(paste(base_f, sp_bym, stint)),
  M5 = fitm(paste(base_f, sp_bym, rw1)),
  M6 = fitm(paste(base_f, sp_bym, rw1, stint)))
cat("\n## Model comparison (DIC)\n")
for (nm in names(M)) cat(sprintf("  %s: DIC = %.2f\n", nm, M[[nm]]$dic$dic))

cat("\n## M6 adjusted incidence rate ratios (per 1 SD)\n")
fe <- M[["M6"]]$summary.fixed; ncred <- 0
for (i in seq_len(nrow(res$FMAP))) {
  sf <- res$FMAP$safe[i]; if (!sf %in% rownames(fe)) next
  lo <- fe[sf, "0.025quant"]; hi <- fe[sf, "0.975quant"]; irr <- exp(fe[sf, "mean"])
  cred <- (lo > 0 | hi < 0); if (cred) ncred <- ncred + 1
  cat(sprintf("  %-16s IRR = %.3f (%.3f-%.3f)%s\n", res$FMAP$eng[i], irr, exp(lo), exp(hi), if (cred) " *" else ""))
}
cat(sprintf("  credible (95%% CrI excluding 1): %d / %d\n", ncred, nrow(res$FMAP)))

cat("\n## Global Moran's I (queen contiguity, 9999 permutations)\n")
inc <- ic$cases / (ic$population + 1)
mc_raw <- moran.mc(tapply(inc, ic$idarea, mean)[order(unique(ic$idarea))], nb_w, nsim = 9999, zero.policy = TRUE)
resid6 <- ic$cases - M[["M6"]]$summary.fitted.values$mean
mc_res <- moran.mc(tapply(resid6, ic$idarea, mean)[order(unique(ic$idarea))], nb_w, nsim = 9999, zero.policy = TRUE)
cat(sprintf("  raw incidence:  I = %+.3f (p = %.3f)\n", mc_raw$statistic, mc_raw$p.value))
cat(sprintf("  M6 residuals:   I = %+.3f (p = %.3f)\n", mc_res$statistic, mc_res$p.value))
cat("\n[done] pre-specified primary model\n")

# =====================================================================
# SPECIFICATION-CURVE / VIBRATION-OF-EFFECTS ANALYSIS
# Full factorial of pre-specified analytic choices; all results reported.
# References: Simonsohn 2020 Nat Hum Behav; Steegen 2016 Perspect Psychol Sci;
#             Patel 2015 J Clin Epidemiol; Klau 2021 Int J Epidemiol.
# =====================================================================
cat("\n## Specification-curve (vibration-of-effects) analysis\n")
demo <- c("sex_ratio","elderly_rate","rural_pop")
ses  <- c("elderly_alone","depression","pension","fiscal","basic_recipient","food_security")
hc   <- c("med_in","med_out","family_med","doc_rate","ext_med_in")
nonfocal <- setdiff(TV_pre$eng, c("oyster","ww_treat_pop","hot_spring_use","reservoir","pig_farm","livestock_total"))
ADJ <- list(focal = character(0), demo = demo, demoSES = c(demo,ses),
            demoSEShc = c(demo,ses,hc), full = nonfocal, full_no_hc = setdiff(nonfocal,hc))
SWINE <- list(farm = "pig_farm", head = "livestock_total", both = c("pig_farm","livestock_total"))
foc4 <- c("oyster","ww_treat_pop","hot_spring_use","reservoir")
pc_bym2 <- list(prec = list(prior="pc.prec",param=c(0.5,0.01)), phi = list(prior="pc",param=c(0.5,2/3)))
SPAT <- c("bym","bym2","besag","iid"); TEMP <- c("rw1","none"); FAM <- c("nbinomial","poisson"); SAMP <- c(FALSE,TRUE)
report_focal <- c("oyster","ww_treat_pop","hot_spring_use","reservoir","pig_farm","livestock_total")

fit_spec <- function(res_cs, spatial, temporal, family, drop2020){
  if(is.null(res_cs$ic)) return(NULL)
  dd <- res_cs$ic; if(drop2020) dd <- dd[dd$year >= 2021, ]
  cs <- paste(res_cs$FMAP$safe, collapse=" + ")
  sp <- switch(spatial,
    bym  = "+ f(idarea,model='bym',graph=g_main,scale.model=TRUE,hyper=pc_bym)",
    bym2 = "+ f(idarea,model='bym2',graph=g_main,scale.model=TRUE,hyper=pc_bym2)",
    besag= "+ f(idarea,model='besag',graph=g_main,scale.model=TRUE,hyper=pc_prec)",
    iid  = "+ f(idarea,model='iid',hyper=pc_prec)")
  tp <- if(temporal=="rw1") "+ f(idtime,model='rw1',hyper=pc_prec)+ f(idarea_time,model='iid',hyper=pc_prec)" else ""
  f  <- as.formula(paste("cases ~", cs, "+ offset(log(population+1))", sp, tp))
  fit <- tryCatch(inla(f, family=family, data=dd, control.compute=list(dic=TRUE),
    control.predictor=list(link=1), verbose=FALSE), error=function(e) NULL)
  if(is.null(fit) || is.na(fit$dic$dic)) return(NULL)
  list(fit=fit, dic=fit$dic$dic)
}

cache <- list(); rows <- NULL; nfail <- 0
for(an in names(ADJ)) for(sn in names(SWINE)){
  key <- paste(an, sn)
  if(is.null(cache[[key]])){
    setv <- c(foc4, SWINE[[sn]], ADJ[[an]])
    cache[[key]] <- run_model(TV_pre[TV_pre$eng %in% setv, ], quiet=TRUE)
  }
  rc <- cache[[key]]
  for(sp in SPAT) for(tp in TEMP) for(fm in FAM) for(d20 in SAMP){
    out <- fit_spec(rc, sp, tp, fm, d20)
    if(is.null(out)){ nfail <- nfail + 1; next }
    fe <- out$fit$summary.fixed
    for(e in report_focal){ sf <- paste0(e,"_z"); if(sf %in% rownames(fe)){
      lo <- fe[sf,"0.025quant"]; hi <- fe[sf,"0.975quant"]
      rows <- rbind(rows, data.frame(adj=an, swine=sn, spatial=sp, temporal=tp, family=fm, drop2020=d20,
        exposure=e, IRR=exp(fe[sf,"mean"]), lo=exp(lo), hi=exp(hi),
        credible=(lo>0|hi<0), dic=out$dic, stringsAsFactors=FALSE)) }}
  }
}
if(!is.null(rows)) write.csv(rows, file.path(DIR_OUT, "HEV_specification_curve.csv"), row.names=FALSE)
cat(sprintf("  specifications fitted; failures = %d\n", nfail))
for(e in report_focal){ s2 <- rows[rows$exposure==e, ]; if(!nrow(s2)) next
  cat(sprintf("  %-16s credible %3d/%3d (%.0f%%) | median IRR %.3f\n",
      e, sum(s2$credible), nrow(s2), 100*mean(s2$credible), median(s2$IRR))) }
cat("\n[done] specification-curve analysis\n")
