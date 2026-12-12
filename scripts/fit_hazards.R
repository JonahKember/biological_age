suppressPackageStartupMessages({library(pammtools); library(mgcv); library(survival)})

args <- commandArgs(TRUE)
training <- read.csv(args[1])
features <- readLines(args[2])
folder <- args[3]

for (feature in features) {
    d <- training[training$follow_up > 0, c("follow_up", "MORTSTAT", "age", feature)]
    names(d)[4] <- "x"
    bounds <- quantile(d$x, c(.025, .975))
    d <- subset(d, x >= bounds[1] & x <= bounds[2])
    d$id <- seq_len(nrow(d))
    end <- max(d$follow_up)
    cuts <- sort(unique(c(seq(0, end, by=1), end)))
    ped <- as_ped(d, Surv(follow_up,MORTSTAT) ~ x + age, cut=cuts)

    # The last interval may be shorter than one year.
    totals <- rowsum(cbind(exposure=exp(ped$offset), events=ped$ped_status), ped$id)
    ids <- as.integer(rownames(totals))
    stopifnot(setequal(ids, seq_len(nrow(d))),
              isTRUE(all.equal(unname(totals[,"exposure"]), d$follow_up[ids], tolerance=1e-10)),
              all(totals[,"events"] == d$MORTSTAT[ids]))

    distinct <- length(unique(d$x))
    if (distinct < 3) stop(paste("Insufficient distinct training values:", feature))
    fit <- gam(ped_status ~ te(tend,x,k=c(5,min(5,distinct))) + age,
               data=ped, family=poisson(), method="REML", offset=ped$offset, gamma=1)
    if (!fit$converged) stop(paste("Model did not converge:", feature))

    times <- cuts[-1]
    values <- seq(min(d$x), max(d$x), length.out=100)
    prediction <- expand.grid(tend=times, x=values)
    prediction$age <- mean(d$age)
    rates <- matrix(predict(fit, prediction, type="response"), nrow=100, byrow=TRUE)
    cumulative <- drop(rates %*% diff(c(0,times)))
    axis <- round(values,3)
    if (anyDuplicated(axis)) axis <- values
    write.csv(data.frame(x=axis, h=cumulative),file.path(folder,paste0(feature,".csv")),row.names=FALSE)
}
