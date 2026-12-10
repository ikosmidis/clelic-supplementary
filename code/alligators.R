base_path <- "~/Repositories/clelic-supplementary/"
fig_path <- file.path(base_path, "figures")
tab_path <- file.path(base_path, "tables")
fig_file <- file.path(fig_path, "alli.pdf")
tab_file <- file.path(tab_path, "alli.tex")


## library("brglm2")
library("focuson")
library("detectseparation")
library("enrichwith")
library("ggplot2")
library("patchwork")
library("tinytable")

pois_to_mult <- function(b, response = "foodchoice") {
    parts <- strsplit(names(b), ":", fixed = TRUE)
    keep <- vapply(parts, function(z)
        any(startsWith(z, response)), logical(1))
    parts <- parts[keep]
    categories <- vapply(parts, function(z)
        substring(z[startsWith(z, response)], nchar(response) + 1L),
        character(1))
    terms <- vapply(parts, function(z) {
        z <- rev(z[!startsWith(z, response)])
        if (length(z)) paste(z, collapse = ":") else "(Intercept)"
    }, character(1))
    out <- matrix(
        NA_real_,
        length(unique(categories)), length(unique(terms)),
        dimnames = list(unique(categories), unique(terms))
    )
    inds <- cbind(match(categories, rownames(out)), match(terms, colnames(out)))
    out[inds] <- unname(b[keep])
    out
}


data("alligators", package = "brglm2")

## glm() output
allig_pois <- glm(freq ~ lake * gender * size + foodchoice * (size + gender * lake),
                 family = poisson(),
                 data = alligators)
## Classification
allig_sep <- update(allig_pois, method = detectseparation::detect_separation)


## Table
tab <- pois_to_mult(coef(allig_sep)  + coef(allig_pois))
tab <- ifelse(is.na(tab), "",
       ifelse(tab == -Inf, "$\\to -\\infty$",
       ifelse(tab == Inf, "$\\to +\\infty$", sprintf("$%.2f$", tab))))
tab <- cbind(row.names(tab), tab)

new_names <- c("", "1", "S", "G", "Ok", "Tr", "Ge", "G:Ok", "G:Tr", "G:Ge")

caption <- paste(
    "Maximum likelihood estimates of the parameters of the baseline-category",
    "logit model in Example~\\ref{ex:alli}.",
    "Blank entries indicate indeterminacy.",
    "The reference response category is Fish. Each row reports coefficient estimates",
    "for the log odds of the indicated category relative to Fish.",
    "1 corresponds to intercepts;",
    "S encodes size (1 for greater than $2.3$ meters long, 0 otherwise);",
    "G encodes gender (1 for female, 0 for male);",
    "Ok, Tr, and Ge are dummy variables for lakes Oklawaha, Trafford, and George,",
    "respectively (using Hancock as the reference lake), and",
    "G:Ok, G:Tr, and G:Ge represent the corresponding",
    "interactions with G."
)
data.frame(tab) |>
    setNames(new_names) |>
    tt(caption = caption) |>
    style_tt(align = "lrrrrrrrrr") |>
    theme_latex(outer = "label={tab:alli}",
                inner = "cells={font=\\small}",
                placement = "t!") |>
    save_tt(tab_file, overwrite = TRUE)




nams1 <- c("lakeOklawaha:foodchoiceReptile", "lakeTrafford:foodchoiceReptile")
nams2 <- c("lakeGeorge:foodchoiceReptile", "lakeGeorge:genderFemale:foodchoiceReptile")

d_allig_pois <- get_dmodel_function(allig_pois)
loglik <- function(pars) sum(d_allig_pois(coefficients = pars, log = TRUE))
score <- get_score_function(allig_pois)

p_ok <- profile_focus(loglik = loglik,
                      score = score,
                      on = function(theta) theta[nams1[1]],
                      mle = coef(allig_pois),
                      approach = "focus_grid", focus_range = c(-2, 20),
                      grid_size = 100)
p_tr <- profile_focus(loglik = loglik,
                      score = score,
                      on = function(theta) theta[nams1[2]],
                      mle = coef(allig_pois),
                      approach = "focus_grid", focus_range = c(-2, 20),
                      grid_size = 100)
p_okmtr <- profile_focus(loglik = loglik,
                         score = score,
                         on = function(theta) exp(diff(theta[nams1])),
                         mle = coef(allig_pois),
                         approach = "focus_grid", focus_range = c(0.01, 10),
                         grid_size = 100)
p_ge <- profile_focus(loglik = loglik,
                      score = score,
                      on = function(theta) theta[nams2[1]],
                      mle = coef(allig_pois),
                      approach = "focus_grid", focus_range = c(-4, 4),
                      grid_size = 100)
p_geg <- profile_focus(loglik = loglik,
                       score = score,
                       on = function(theta) theta[nams2[2]],
                       mle = coef(allig_pois),
                       approach = "focus_grid", focus_range = c(-4, 4),
                       grid_size = 100)
p_gepgeg <- profile_focus(loglik = loglik,
                          score = score,
                          on = function(theta) exp(sum(theta[nams2])),
                          mle = coef(allig_pois),
                          approach = "focus_grid", focus_range = c(0.001, 10),
                          grid_size = 100)


dat <- rbind(
    data.frame(p_ok[c("psi", "loglik")], parameter = "beta[list(Reptile, Ok)]"),
    data.frame(p_tr[c("psi", "loglik")], parameter = "beta[list(Reptile, Tr)]"),
    data.frame(p_okmtr[c("psi", "loglik")], parameter = "e^{beta[list(Reptile, Tr)]} / e^{beta[list(Reptile, Ok)]}"),
    data.frame(p_ge[c("psi", "loglik")], parameter = "beta[list(Reptile, Ge)]"),
    data.frame(p_geg[c("psi", "loglik")], parameter = "beta[list(Reptile, G:Ge)]"),
    data.frame(p_gepgeg[c("psi", "loglik")], parameter = "e^{beta[list(Reptile, Ge)]}~e^{beta[list(Reptile, G:Ge)]}")
    )

levs <- c(paste0("beta[", c("list(Reptile, Ok)", "list(Reptile, Tr)"), "]"),
          "e^{beta[list(Reptile, Tr)]} / e^{beta[list(Reptile, Ok)]}",
          paste0("beta[", c("list(Reptile, Ge)", "list(Reptile, G:Ge)"), "]"),
          "e^{beta[list(Reptile, Ge)]}~e^{beta[list(Reptile, G:Ge)]}")
dat <- transform(dat,
                 parameter = factor(parameter, levels = levs, ordered = TRUE))

ml_ests <- c(coef(allig_pois)[nams1[1]] + coef(allig_sep)[nams1[1]],
             coef(allig_pois)[nams1[2]] + coef(allig_sep)[nams1[2]],
             exp(diff(coef(allig_pois)[nams1])),
             coef(allig_pois)[nams2[1]] + coef(allig_sep)[nams2[1]],
             coef(allig_pois)[nams2[2]] + coef(allig_sep)[nams2[2]],
             exp(sum(coef(allig_pois)[nams2])))
ml_ests[is.infinite(ml_ests)] <- NA
estimates <- data.frame(parameter = factor(levs, levels = levs, ordered = TRUE),
                        estimate = ml_ests)

p_coefs <- ggplot(dat) +
    geom_hline(aes(yintercept = logLik(allig_pois) - qchisq(0.95, 1) / 2), lty = 1, col = "darkgrey") +
    geom_hline(aes(yintercept = logLik(allig_pois)), lty = 2, col = "darkgrey") +
    geom_line(aes(psi, loglik), lty = 1) +
    facet_wrap(~ parameter, scales = "free_x", labeller = label_parsed, nrow = 2) +
    ylim(c(-100, -96)) +
    geom_vline(data = estimates, aes(xintercept = estimate), col = "lightgray") +
    labs(y = "Profile log-likelihood", x = NULL) +
    theme_minimal() +
    theme(panel.grid.minor.x = element_blank(),
          panel.grid.major.x = element_blank())

pdf(fig_file, width = 7, height = 2.5)
print(p_coefs)
dev.off()


## Log odds ratio for Reptile versus Fish as primary food choice,
## comparing Trafford with Oklawaha among males
classify_linear_combination(allig_sep, a = c("lakeOklawaha:foodchoiceReptile" = -1,
                                             "lakeTrafford:foodchoiceReptile"=  1))
## Log odds ratio for Reptile versus Fish as primary food choice,
## comparing George with Hancock among females
classify_linear_combination(allig_sep, a = c("lakeGeorge:foodchoiceReptile" = 1,
                                             "lakeGeorge:genderFemale:foodchoiceReptile" = 1))

