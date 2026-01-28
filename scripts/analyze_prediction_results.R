library(dplyr)
library(boot)
library(ggplot2)
library(survival)
library(JinkoStats)

boot_mean <- function(x, boot.size) {
  boot.result <- boot(
    sim = "ordinary",
    data = x,
    statistic = function(data, indices) {
      mean(data[sample(length(data), size = boot.size, replace = TRUE)])
    },
    R = 1000
  )
  boot.result.ci <- boot.ci(boot.result, type = "perc")
  data.frame(VALUE = mean(x), LOW = boot.result.ci$percent[4], HIGH = boot.result.ci$percent[5])
}

# CORALreef AddOn
input.path <- 'data/predict.csv'
df <- read.csv(input.path)

x <- df %>% group_by(scalarId, armId) %>% summarize(mean(value), sd(value))
View(x)

summary(df %>% filter(armId == "MK", scalarId == "baselineLpa"))
table(df %>% filter(scalarId == "initLLT.tmin") %>% select(value)) / 500


df %>% filter(scalarId == "relChangeLDLcW2") %>% group_by(armId) %>%
  reframe(boot_mean(value, boot.size=75))

df %>% filter(scalarId == "relChangeLDLcW4") %>% group_by(armId) %>%
  reframe(boot_mean(value, boot.size=75))

df %>% filter(scalarId == "relChangeLDLcW6") %>% group_by(armId) %>%
  reframe(boot_mean(value, boot.size=75))

df %>% filter(scalarId == "relChangeLDLcW8") %>% group_by(armId) %>%
  reframe(boot_mean(value, boot.size=75))


plot.df <- rbind(
  data.frame(armId = c("MK", "BA", "EZE", "BA-EZE"), VALUE = 0, LOW = 0, HIGH = 0, TIME = 0),
  df %>% filter(scalarId == "relChangeLDLcW2") %>% group_by(armId) %>%
  reframe(boot_mean(value, boot.size=75)) %>% mutate(TIME = 2),
  df %>% filter(scalarId == "relChangeLDLcW4") %>% group_by(armId) %>%
  reframe(boot_mean(value, boot.size=75)) %>% mutate(TIME = 4),
  df %>% filter(scalarId == "relChangeLDLcW6") %>% group_by(armId) %>%
  reframe(boot_mean(value, boot.size=75)) %>% mutate(TIME = 6),
  df %>% filter(scalarId == "relChangeLDLcW8") %>% group_by(armId) %>%
  reframe(boot_mean(value, boot.size=75)) %>% mutate(TIME = 8)
)
plot.df$armId <- factor(plot.df$armId, levels=c("MK", "BA", "EZE", "BA-EZE"))

p <- Plot.NovaTheme(
  ggplot(plot.df, aes(x = TIME, y = VALUE, color = armId)) +
  geom_line(linewidth = 1.2) +
  geom_errorbar(
            aes(ymin = LOW, ymax = HIGH),
            width=0.2, linewidth=0.8) +
  guides(color = guide_legend(title = "Arm")) +
  ylim(-100, 0) +
  ylab("LDL-C % change from baseline (%)") +
  xlab("Time (weeks)") +
  ggtitle("LDL-C % change from baseline during 8 weeks",
          subtitle = "Mean value in the simulated virtual population (N = 500). Error bars are the 95% predicted\npercentile intervals (PPI) computed from 1000 bootstrap repetitions with a sample size of 75.")
) + theme(text = element_text(color="black", size=13, family="Sans Serif"),
          axis.text = element_text(color="black", size=13, family="Sans Serif"),
          legend.text = element_text(color="black", size=12, family="Sans Serif"))
p
ggsave('data/predict.svg', p,
       width = 5.2, height = 2.6, dpi = 400)

# CORALreef Lipids
input.path <- 'data/predictA.csv'
df <- read.csv(input.path)

wide.df <- tidyr::pivot_wider(df, id_cols = "patientId", names_from = c("armId", "scalarId"), values_from = "value")
filtered.wide.df <- tidyr::drop_na(wide.df)

new.df <- filtered.wide.df %>% tidyr::pivot_longer(!patientId, names_to = "scalar")
x <- new.df %>% group_by(scalar) %>% summarize(mean(value), sd(value))
View(x)

summary(filtered.wide.df$`MK_baselineLpa`)
summary(filtered.wide.df$`MK_baselineTriglycerides`)

boot_mean(filtered.wide.df$`MK_relChangeLDLcW8`, boot.size=1400)
boot_mean(filtered.wide.df$`MK_relChangeLDLcW12`, boot.size=1400)
boot_mean(filtered.wide.df$`MK_relChangeLDLcW24`, boot.size=1400)
boot_mean(filtered.wide.df$`MK_relChangeLDLcW36`, boot.size=1400)
boot_mean(filtered.wide.df$`MK_relChangeLDLcW52`, boot.size=1400)

boot_mean(filtered.wide.df$`Placebo_relChangeLDLcW8`, boot.size=1400)
boot_mean(filtered.wide.df$`Placebo_relChangeLDLcW12`, boot.size=1400)
boot_mean(filtered.wide.df$`Placebo_relChangeLDLcW24`, boot.size=1400)
boot_mean(filtered.wide.df$`Placebo_relChangeLDLcW36`, boot.size=1400)
boot_mean(filtered.wide.df$`Placebo_relChangeLDLcW52`, boot.size=1400)

plot.df <- rbind(
  data.frame(armId = "Placebo", VALUE = 0, LOW = 0, HIGH = 0, TIME = c(0, 8, 12, 24, 36, 52)),
  data.frame(armId = "MK", VALUE = 0, LOW = 0, HIGH = 0, TIME = 0),
  boot_mean(filtered.wide.df$`MK_relChangeLDLcW8`, boot.size=1400) %>% mutate(TIME = 8, armId = "MK"),
  boot_mean(filtered.wide.df$`MK_relChangeLDLcW12`, boot.size=1400) %>% mutate(TIME = 12, armId = "MK"),
  boot_mean(filtered.wide.df$`MK_relChangeLDLcW24`, boot.size=1400) %>% mutate(TIME = 24, armId = "MK"),
  boot_mean(filtered.wide.df$`MK_relChangeLDLcW36`, boot.size=1400) %>% mutate(TIME = 36, armId = "MK"),
  boot_mean(filtered.wide.df$`MK_relChangeLDLcW52`, boot.size=1400) %>% mutate(TIME = 52, armId = "MK")
)

p <- Plot.NovaTheme(
  ggplot(plot.df, aes(x = TIME, y = VALUE, color = armId)) +
  geom_line(linewidth = 1.2) +
  geom_errorbar(
            aes(ymin = LOW, ymax = HIGH),
            width=0.6, linewidth=0.8) +
  guides(color = guide_legend(title = "Arm")) +
  ylim(-100, 0) +
  ylab("LDL-C % change\nfrom baseline (%)") +
  xlab("Time (weeks)") +
  ggtitle("")
#  ggtitle("LDL-C % change from baseline during 52 weeks",
#          subtitle = "Mean value in the simulated virtual population (N = 18759). Error bars are the 95% predicted\npercentile intervals (PPI) computed from 1000 bootstrap repetitions with a sample size of 1400.")
) + theme(text = element_text(color="black", size=13, family="Sans Serif"),
          axis.text = element_text(color="black", size=13, family="Sans Serif"),
          legend.text = element_text(color="black", size=12, family="Sans Serif"))
p
ggsave('data/predictA.svg', p,
       width = 5.2, height = 2.6, dpi = 400)

write.csv(filtered.wide.df, 'data/predictB.csv')

# Additional prediction
source('scripts/utils.R')

boot_HR <- function(ArmOne.dtf, ArmTwo.dtf) {
  ArmOne.dtf$arm <- "1"
  ArmTwo.dtf$arm <- "2"
  Cox.mdl        <- coxph(Surv(time, status) ~ arm, data = rbind(ArmOne.dtf, ArmTwo.dtf))
  HRtrial0.vec   <- round(x = exp(coef(Cox.mdl)[1]), digits = 3)
  SurvArmOne.list <- Survival.Bootstrap(SampleSize   = 1400,
                                        NbBootstraps = 100,
                                        SurvivalData = ArmOne.dtf,
                                        NbClusters   = 8)
  SurvArmTwo.list <- Survival.Bootstrap(SampleSize   = 1400,
                                        NbBootstraps = 100,
                                        SurvivalData = ArmTwo.dtf,
                                        NbClusters   = 8)

  resCox.dtf <- BootstrapCox.fun(BootDataCtrl.dtf = SurvArmOne.list$SimulatedDataAllSamples.dtf,
                                 BootDataTrtd.dtf = SurvArmTwo.list$SimulatedDataAllSamples.dtf)
  resCox.dtf <- resCox.dtf %>% mutate_at(c('HR', 'HR95LoCI', 'HR95HiCI'), as.numeric)
  data.frame(VALUE = HRtrial0.vec,
    LOW = mean(resCox.dtf$HR95LoCI, na.rm = T),
    HIGH = mean(resCox.dtf$HR95HiCI[is.finite(resCox.dtf$HR95HiCI)], na.rm = T))
}

set.seed(42)
boot_HR(data.frame(filtered.wide.df %>%
                     reframe(time = `Placebo_timeOfMACE`, status = `Placebo_isMACE`)),
        data.frame(filtered.wide.df %>%
                     reframe(time = `MK_timeOfMACE`, status = `MK_isMACE`)))

boot_HR(data.frame(filtered.wide.df %>%
                     reframe(time = `Placebo_timeOfCvDeath`, status = `Placebo_isCvDeath`)),
        data.frame(filtered.wide.df %>%
                     reframe(time = `MK_timeOfCvDeath`, status = `MK_isCvDeath`)))

boot_HR(data.frame(filtered.wide.df %>%
                     reframe(time = `Placebo_obsTimeOfMI`, status = `Placebo_isMI`)),
        data.frame(filtered.wide.df %>%
                     reframe(time = `MK_obsTimeOfMI`, status = `MK_isMI`)))

boot_HR(data.frame(filtered.wide.df %>%
                     reframe(time = `Placebo_obsTimeOfIscStroke`, status = `Placebo_isIscStroke`)),
        data.frame(filtered.wide.df %>%
                     reframe(time = `MK_obsTimeOfIscStroke`, status = `MK_isIscStroke`)))

boot_HR(data.frame(filtered.wide.df %>%
                     reframe(time = `Placebo_obsTimeOfMajorAdverseLimbEvent`, status = `Placebo_isMajorAdverseLimbEvent`)),
        data.frame(filtered.wide.df %>%
                     reframe(time = `MK_obsTimeOfMajorAdverseLimbEvent`, status = `MK_isMajorAdverseLimbEvent`)))

# CORALreef Lipids - baseline risk factors
input.path <- 'data/predictC.csv'
df <- read.csv(input.path)

wide.df <- tidyr::pivot_wider(df, id_cols = "patientId", names_from = c("armId", "scalarId"), values_from = "value")
filtered.wide.df <- tidyr::drop_na(wide.df)

new.df <- filtered.wide.df %>% tidyr::pivot_longer(!patientId, names_to = "scalar")
x <- new.df %>% group_by(scalar) %>% summarize(mean(value), sd(value))
View(x)

summary(filtered.wide.df$`MK_baselineCRP`)
sum(filtered.wide.df$`crossArms_eGFR.tmin` < 60) / nrow(filtered.wide.df) * 100
sum(filtered.wide.df$`MK_baselineLDLc` >= 70) / nrow(filtered.wide.df) * 100
sum(filtered.wide.df$`MK_baselineLDLc` >= 100) / nrow(filtered.wide.df) * 100

history <- filtered.wide.df$`crossArms_isPriorChd.tmin` +
  filtered.wide.df$`crossArms_isPriorCbvd.tmin` +
  filtered.wide.df$`crossArms_isPriorPad.tmin`
sum(history == 0) / nrow(filtered.wide.df) * 100

