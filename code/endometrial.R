base_path <- "~/Repositories/clelic-supplementary/"
fig_path <- file.path(base_path, "figures")
tab_path <- file.path(base_path, "tables")
fig_file <- file.path(fig_path, "endo.pdf")
tab_file <- file.path(tab_path, "endo.tex")

## library("brglm2")
library("focuson")
library("detectseparation")
library("enrichwith")
library("ggplot2")
library("patchwork")
library("dplyr")
library("tinytable")

data("endometrial", package = "detectseparation")

endo <- endometrial |>
    transform(NV = factor(NV, levels = c(1, 0),
                          labels = c("present", "absent")))
endo_fit <- glm(HG ~ NV * PI + EH,
                data = endo, family = binomial("cloglog"))

## Get log-likelihood function and its gradient
d_endo_fit <- get_dmodel_function(endo_fit)
loglik <- function(pars) sum(d_endo_fit(coefficients = pars, log = TRUE))
score <- get_score_function(endo_fit)

## Compute profile log-likelihoods for each regression parameter and the
## PI slope among patients without neovascularization, adjusted for EH
pp_NV <- profile_focus(loglik = loglik,
                       score = score,
                       on = function(theta) theta["NVabsent"],
                       mle = coef(endo_fit),
                       approach = "focus_grid", focus_range = c(-4.5, 3),
                       grid_size = 100)
pp_PI <- profile_focus(loglik = loglik,
                       score = score,
                       on = function(theta) theta["PI"],
                       mle = coef(endo_fit),
                       approach = "focus_grid", focus_range = c(-4.5, 4.5),
                       grid_size = 100)
pp_EH <- profile_focus(loglik = loglik,
                       score = score,
                       on = function(theta) theta["EH"],
                       mle = coef(endo_fit),
                       approach = "focus_grid", focus_range = c(-4.5, -1),
                       grid_size = 100)
pp_NVPI <- profile_focus(loglik = loglik,
                         score = score,
                         on = function(theta) theta["NVabsent:PI"],
                         mle = coef(endo_fit),
                         approach = "focus_grid", focus_range = c(-4.5, 4.5),
                         grid_size = 100)
pp_PIpNVPI <- profile_focus(loglik = loglik,
                            score = score,
                            on = function(theta) theta["PI"] + theta["NVabsent:PI"],
                            mle = coef(endo_fit),
                            approach = "focus_grid", focus_range = c(-0.15, 0.05),
                            grid_size = 100)

dat <- rbind(
    data.frame(pp_NV[c("psi", "loglik")], parameter = "beta[NV]"),
    data.frame(pp_PI[c("psi", "loglik")], parameter = "beta[PI]"),
    data.frame(pp_EH[c("psi", "loglik")], parameter = "beta[EH]"),
    data.frame(pp_NVPI[c("psi", "loglik")], parameter = "beta[NV:PI]"),
    data.frame(pp_PIpNVPI[c("psi", "loglik")], parameter = "beta[PI] + beta[NV:PI]")
)
levs <- c(paste0("beta[", c("NV", "PI", "EH", "NV:PI"), "]"),
          "beta[PI] + beta[NV:PI]")
dat <- transform(dat,
                 parameter = factor(parameter, levels = levs, ordered = TRUE))

endo_sep <- update(endo_fit, method = "detect_separation")

ml_ests <- c(coef(endo_sep)[-1] + coef(endo_fit)[-1], coef(endo_fit)["PI"] + coef(endo_fit)["NVabsent:PI"])
estimates <- data.frame(parameter = factor(levs, levels = levs, ordered = TRUE),
                        estimate = ml_ests)

p_coefs <- ggplot(dat |> subset(parameter != "beta[PI] + beta[NV:PI]")) +
    geom_line(aes(psi, loglik), lty = 1) +
    geom_hline(aes(yintercept = logLik(endo_fit)), lty = 2, col = "darkgrey") +
    geom_vline(data = estimates |> subset(parameter != "beta[PI] + beta[NV:PI]"),
               aes(xintercept = estimate), col = "lightgray") +
    facet_wrap(~ parameter, scales = "free_x", labeller = label_parsed, ncol = 2) +
    ylim(c(-29, -27)) +
    labs(y = "Profile log-likelihood", x = NULL) +
    theme_minimal() +
    theme(panel.grid.minor.x = element_blank(),
          panel.grid.major.x = element_blank())
p_slope <- ggplot(dat |> subset(parameter == "beta[PI] + beta[NV:PI]")) +
    geom_line(aes(psi, loglik), lty = 1) +
    geom_hline(aes(yintercept = logLik(endo_fit)), lty = 2, col = "darkgrey") +
    geom_vline(data = estimates |> subset(parameter == "beta[PI] + beta[NV:PI]"),
               aes(xintercept = estimate), col = "lightgray") +
    facet_wrap(~ parameter, scales = "free", labeller = label_parsed) +
    ylim(c(-29, -27)) +
    labs(y = "Profile log-likelihood", x = NULL) +
    theme_minimal() +
    theme(panel.grid.minor.x = element_blank(),
          panel.grid.major.x = element_blank())
out <- p_coefs + p_slope + plot_layout(axis_titles = "collect")

pdf(fig_file, width = 7, height = 2.5)
print(out)
dev.off()


## Only estimates
endo_PI_eff <- classify_linear_combination(endo_sep, a = c("PI" = 1, "NVabsent:PI" = 1))
new_names <- c("Parameter", "glm()", "Classification", "ML estimate")

## Also standard errors
param <- rep(estimates$parameter, each = 2)
eff_est <- coef(endo_fit)["PI"] + coef(endo_fit)["NVabsent:PI"]
a <- c(0, 0, 1, 0, 1)
eff_se <- sqrt(sum(a * (vcov(endo_fit) %*% a)))
glm_fit <- c(t(
    rbind(coef(summary(endo_fit))[-1, c("Estimate", "Std. Error")],
    c(eff_est, eff_se))))
classi <- rep(c(endo_sep$classification[-1],  endo_PI_eff$classification), each = 2)
flags <- rep(c(coef(endo_sep)[-1], coef(endo_PI_eff)), each = 2)
flags[seq(2, 10, 2)] <- ifelse(classi[seq(2, 10, 2)] == "finite", 0, NA)
ml_fit <- glm_fit + flags
param <- recode_values(param,
                       "beta[NV]" ~ "$\\beta_{\\rm NV}$",
                       "beta[PI]" ~ "$\\beta_{\\rm PI}$",
                       "beta[EH]" ~ "$\\beta_{\\rm EH}$",
                       "beta[NV:PI]" ~ "$\\beta_{\\rm NV:PI}$",
                       "beta[PI] + beta[NV:PI]" ~ "$\\beta_{\\rm PI} + \\beta_{\\rm NV:PI}$")
tab <- data.frame(parameter = param,
                  glm = glm_fit,
                  classification = classi,
                  estimate = ml_fit)

caption <- "Numerical estimates and estimated standard errors (in parentheses), as reported by the \\texttt{glm()} R function, the classification of the estimates according to Theorem~\\ref{thm:lps}, and the actual maximum likelihood estimates (ML estimate) of the parameters of the model in Example~\\ref{ex:endo}. In the final column, blank point estimates indicate indeterminacy, and standard errors are reported only for finite estimates."


est_fun <- function(num, parenthesis = TRUE) {
    case_when(
        is.na(num) ~ "",
        is.infinite(num) & num > 0 ~ "{$\\to \\infty$}",
        is.infinite(num) & num < 0 ~ "{$\\to -\\infty$}",
        .default = sprintf("%.2f", num)
    )
}

se_fun <- function(x, parenthesis = TRUE) {
    ifelse(is.na(x), "", sprintf("(%.2f)", as.numeric(x)))
}

tab |>
    setNames(new_names) |>
    tt(caption = caption) |>
    format_tt(j = c(2, 4), digits = 2, num_fmt = "decimal", num_zero = TRUE) |>
    format_tt(i = seq(1, 9, 2), j = c(2, 4), fn = est_fun) |>
    format_tt(i = seq(2, 10, 2), j = c(2, 4), fn = se_fun) |>
    style_tt(align = "ldld") |>
    style_tt(i = seq(1, 10, 2), j = c(1, 3), rowspan = 2, alignv = "t") |>
    style_tt(i = c(3, 5, 7, 9), line = "t", line_width = 0.05) |>
    theme_latex(outer = "label={tab:endo}",
                inner = "cells={font=\\small}",
                placement = "t!") |>
    save_tt(tab_file, overwrite = TRUE)

