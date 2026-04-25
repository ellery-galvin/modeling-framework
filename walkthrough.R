library(tidyverse)


# Return the model summary without estimates 
# for the variables that match the string called exception.  
summary_except <- function(model, exception) {
  out <- summary(model)
  out$coefficients <- out$coefficients[  !grepl(exception, row.names(out$coefficients)),  ]
  return(out)
}


# Pivot simulated data into long form
pivot_longer_sim <- function(df) {
  df %>%
    rename(observed = gray) %>%
    pivot_longer(cols = c(contains("sim"), observed), names_to = "data.source", values_to = "gray") %>%
    mutate(data.source = str_replace(data.source, pattern = "sim_\\d+", "predicted"))
}

# Scale the simulated data to the upper limit of the observed data
scale_beta_to_upper_limit <- function(df) {
  df %>%
    mutate(across(contains("sim"), function(x) {x * beta.upper.limit}))
}

# Add aesthetic elements to a predicitive check plot
plot_predictive_aes <- function(plot.base, name) {
    plot.base + 
    scale_fill_brewer(
        palette = "Set1",
        name = "Data Source",
        labels = c("Observed", "Predicted")
    ) +
    theme_bw() + 
    theme(
      axis.text.x = element_text(
        angle = 45,
        vjust = 0.5
      )
    ) +
    labs(
        y = "Receptor Density",
        x = "Experimental Group",
        title = name
    )
}

#### This function is written by AI, checked carefully by the authors
# Simulate from a fitted glmmTMB mixed beta model.
# This helper is intentionally narrow in scope:
# 1) beta family only,
# 2) logit link only, and
# 3) one random intercept term of the form (1 | group).
# The function mirrors lme4-style simulate output and
# Unlike glmmTMB package implementation, supports re.form for conditional versus population-level simulation.
simulate.glmm <- function(object, nsim = 1, seed = NULL, re.form = NULL, newdata = NULL) {

    # Confirm the input is a fitted glmmTMB model.
    if (!inherits(object, "glmmTMB")) {
        stop("simulate.glmm() requires `object` to be a fitted glmmTMB model.")
    }

    # Confirm the family and link are beta with logit.
    fam <- family(object)
    fam.name <- fam$family
    link.name <- fam$link
    if (!(fam.name %in% c("beta", "beta_family"))) {
        stop("simulate.glmm() currently supports beta-family models only.")
    }
    if (!identical(link.name, "logit")) {
        stop("simulate.glmm() currently supports the logit link only.")
    }

    # Extract random-effects terms from the fitted model formula.
    re.terms <- lme4::findbars(stats::formula(object))

    # Enforce exactly one random-effects term.
    if (length(re.terms) != 1) {
        stop("simulate.glmm() requires exactly one random effect term, e.g. (1 | rat).")
    }

    # Read the left and right sides of the random-effects term.
    # For the supported form (1 | rat), left side is 1 and right side is group name.
    re.lhs <- re.terms[[1]][[2]]
    re.rhs <- re.terms[[1]][[3]]

    # Guardrail: only allow random intercepts, not random slopes.
    if (!identical(as.character(re.lhs), "1")) {
        stop("simulate.glmm() supports random intercepts only: (1 | group).")
    }

    # Name of the grouping variable, such as 'rat'.
    group.var <- as.character(re.rhs)

    # If newdata is not supplied, use the original model frame.
    if (is.null(newdata)) {
        newdata <- model.frame(object)
    }

    # Confirm that the grouping variable exists in newdata.
    if (!(group.var %in% names(newdata))) {
        stop(paste0("Grouping variable `", group.var, "` not found in `newdata`."))
    }

    # Parse re.form in lme4 style:
    # NULL  -> condition on estimated random intercepts (BLUPs),
    # NA/~0 -> ignore BLUPs and draw new random intercepts from N(0, sigma_b^2).
    use.conditional.re <- is.null(re.form)
    use.population.re <- isTRUE(is.na(re.form)) ||
        (inherits(re.form, "formula") && identical(as.character(re.form), c("~", "0")))

    # Reject unsupported re.form values so behaviour stays transparent.
    if (!(use.conditional.re || use.population.re)) {
        stop("Supported re.form values are NULL, NA, or ~0.")
    }

    # Number of rows to simulate per draw.
    n <- nrow(newdata)

    # Match lme4-style output names.
    sim.names <- paste0("sim_", seq_len(nsim))

    # Set a reproducible seed if requested.
    if (!is.null(seed)) {
        set.seed(seed)
    }

    # Extract beta precision (phi) from the fitted model.
    # For beta_family in glmmTMB: Var(Y) = mu * (1 - mu) / (phi + 1).
    phi <- as.numeric(sigma(object))[1]
    if (!is.finite(phi) || phi <= 0) {
        stop("Could not extract a valid beta precision parameter from sigma(object).")
    }

    # For population-level simulation we need fixed-only linear predictors.
    # re.form = NA means random effects are set to zero in prediction.
    eta.fixed <- predict(
        object,
        newdata = newdata,
        type = "link",
        re.form = NA
    )

    # Prepare group indexing once for efficiency.
    group.factor <- factor(newdata[[group.var]])
    group.levels <- levels(group.factor)

    # For population-level simulation, extract the random intercept SD.
    # The (1,1) entry in VarCorr for a random intercept term is its variance.
    if (use.population.re) {
        vc <- as.matrix(glmmTMB::VarCorr(object)$cond[[group.var]])
        sd.b <- sqrt(vc[1, 1])
        if (!is.finite(sd.b) || sd.b < 0) {
            stop("Could not extract a valid random-intercept SD from VarCorr(object).")
        }
    }

    # Allocate a list of simulations, one vector per draw.
    sim.list <- vector("list", nsim)

    # Generate each simulation draw.
    for (i in seq_len(nsim)) {

        # Case 1: conditional simulation uses the fitted random intercepts (BLUPs).
        if (use.conditional.re) {
            eta <- predict(
                object,
                newdata = newdata,
                type = "link",
                re.form = NULL
            )

        # Case 2: population-level simulation draws a fresh random intercept for each group.
        } else {
            b.i <- stats::rnorm(length(group.levels), mean = 0, sd = sd.b)
            names(b.i) <- group.levels
            eta <- eta.fixed + b.i[as.character(group.factor)]
        }

        # Transform from logit scale to the beta mean scale mu in (0, 1).
        mu <- plogis(eta)

        # Numerical guardrails to avoid exactly 0 or 1 for beta shapes.
        eps <- sqrt(.Machine$double.eps)
        mu <- pmin(pmax(mu, eps), 1 - eps)

        # Convert mean/precision parameterization to beta shape parameters.
        shape1 <- mu * phi
        shape2 <- (1 - mu) * phi

        # Draw simulated responses on the same scale as gray.scaled (0 to 1).
        sim.list[[i]] <- stats::rbeta(n, shape1 = shape1, shape2 = shape2)
    }

    # Return in lme4-style format: data frame with columns sim_1, sim_2, ...
    sim.df <- as.data.frame(sim.list, optional = TRUE)
    names(sim.df) <- sim.names
    rownames(sim.df) <- rownames(newdata)
    return(sim.df)
}




# Load the data from csv
df <- read.csv("walkthrough.csv")


# Anatomically ordered drn.regions to use as ordered factor levels
drn.region.levels <- c("DRD", "DRV", "DRVL")


# Anatomically ordered locations including both regions and rc levels
loc.levels <- c("DRD.01", "DRD.02", "DRD.03", "DRD.04", "DRD.05", "DRD.06", "DRD.07", "DRD.08", "DRV.01", "DRV.02", "DRV.03", "DRV.04", "DRV.05", "DRV.06", "DRV.07", "DRV.08", "DRV.09", "DRV.10", "DRV.11", "DRVL.02", "DRVL.03", "DRVL.04", "DRVL.05", "DRVL.06", "DRVL.07", "DRVL.08", "DRVL.09", "DRVL.10", "DRVL.11")


# Use tidyverse to label, order, and cleanup the data.
df <- df %>%
    mutate(
        loc = factor(loc, levels = loc.levels),
        rc.level = factor(rc.level),
        drn.region = factor(drn.region, levels = drn.region.levels),
        diet = factor(diet, levels = c("Control", "Prebiotic")),
        cdr = factor(cdr, levels = c("NLD", "CDR")),
        sdf = factor(sdf, levels = c("HC", "SD"))
    )

# Constant used for scaling simulated data
beta.upper.limit <- max(df$gray, na.rm = TRUE) + 1


# Constants used for creating figures
h.violin <- 3
h.loc <- 9.5
h.ppc.dens <- 4
h.group <- 4.5
h.rc <- 4