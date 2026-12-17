# ==================================================================== #
# O que explica o rendimento acadêmico? Modelagem da posição e da
# dispersão do IRA de estudantes da UFPR via GAMLSS
# Alan Vitor Lima Silva e Gligor Douglas Ortiz (UFPR)
#
# Script com toda a análise e as figuras e tabelas do artigo, extraído
# do arquivo artigo_ira_gb1.Rmd (versão que gerou o PDF
# artigo_regressao_ira.pdf). O texto do artigo foi omitido.
#
# Pacotes: install.packages(c("gamlss", "ggplot2", "patchwork", "hexbin"))
#
# Saídas (na pasta de trabalho, ver getwd()):
#   - figuras_artigo/  : as figuras do artigo em PNG, numeradas na ordem
#                        em que aparecem no texto;
#   - tabelas_artigo/  : as tabelas do artigo em CSV (separador ";");
#   - artigo_cache/    : os modelos ajustados (.rds).
# As tabelas também são impressas no console.
#
# TEMPO: a primeira execução leva cerca de 25 minutos, pois os modelos
# são ajustados na base completa (~75 mil estudantes). Os modelos ficam
# salvos em "artigo_cache"; as execuções seguintes levam poucos minutos.
# Se mudar os dados ou algum modelo, apague essa pasta.
# ==================================================================== #


# -------------------------------------------------------------------- #
# 0. Configuração ----
# -------------------------------------------------------------------- #
library(gamlss)
library(ggplot2)
library(patchwork)
library(hexbin)

# >>> Ajuste aqui o caminho da base de dados <<<
path <- paste0("C:/Users/Gligor/OneDrive/Documentos/",
               "Regressao_Beta_IRA/evasao-anonimizado.csv")

pasta_cache <- "artigo_cache"
pasta_fig   <- "figuras_artigo"
pasta_tab   <- "tabelas_artigo"
for (p in c(pasta_cache, pasta_fig, pasta_tab)) dir.create(p, showWarnings = FALSE)

# Cache: ajusta o modelo uma vez e depois só lê do disco
guarda <- function(nome, expr) {
  arq <- file.path(pasta_cache, paste0(nome, ".rds"))
  if (file.exists(arq)) return(readRDS(arq))
  x <- expr; saveRDS(x, arq); x
}

# Paleta e tema dos gráficos
cor_az <- "#2F6DB5"; cor_lj <- "#E8833A"; cor_cl <- "#D6E4F0"
theme_set(theme_minimal(base_size = 9) +
  theme(plot.title = element_text(face = "bold", size = 9, hjust = 0),
        panel.grid.minor = element_blank(),
        panel.grid.major = element_line(color = "grey92"),
        axis.title = element_text(color = "grey30"),
        strip.text = element_text(face = "bold"),
        legend.position = "bottom"))

# Formatação de números no padrão brasileiro
fmt <- function(x, d = 3) formatC(x, format = "f", digits = d,
                                  decimal.mark = ",", big.mark = ".")
fp  <- function(p) ifelse(p < 0.001, "< 0,001", fmt(p, 3))
pct <- function(x, d = 1) paste0(fmt(100 * x, d), "%")

# Tabelas: imprime no console e grava em CSV.
# (No Rmd, esta função gerava as tabelas formatadas do PDF.)
n_tab <- 0
tab <- function(df, caption, digits = 3, ...) {
  n_tab <<- n_tab + 1
  digits <- rep_len(digits, ncol(df))
  for (j in seq_along(df)) if (is.numeric(df[[j]]))
    df[[j]] <- ifelse(is.na(df[[j]]), "", fmt(df[[j]], digits[j]))
  cat("\n", strrep("=", 72), "\nTabela ", n_tab, ": ", caption, "\n",
      strrep("=", 72), "\n", sep = "")
  print(df, row.names = FALSE, right = FALSE)
  write.csv2(df, file.path(pasta_tab, sprintf("tabela_%02d.csv", n_tab)),
             row.names = FALSE, fileEncoding = "latin1")
  invisible(df)
}

# Figuras: mostra na tela e grava em PNG (mesmo tamanho do artigo)
n_fig <- 0
fig <- function(nome, g, w = 6.3, h = 3) {
  n_fig <<- n_fig + 1
  print(g)
  ggsave(file.path(pasta_fig, sprintf("figura_%02d_%s.png", n_fig, nome)),
         g, width = w, height = h, dpi = 220, bg = "white")
  invisible(g)
}


# -------------------------------------------------------------------- #
# 1. Dados ----
# Remove registros sem IRA/sexo/vagas/candidato-vaga (zeros em vagas e
# rel_cv são tratados como ausentes), embaralha as linhas e exclui IRA
# igual a 0 ou 1 (incompatíveis com distribuições no intervalo (0, 1)).
# -------------------------------------------------------------------- #
bruta <- read.csv2(path, fileEncoding = "latin1", na.strings = c("", "NA", "\\N"))
n_original <- nrow(bruta)
d1 <- bruta[, c("curso_id", "sexo", "turno", "grau", "setor", "vagas", "rel_cv", "ira")]
d1$vagas  <- ifelse(d1$vagas  == 0, NA, d1$vagas)   # zero é impossível: ausente
d1$rel_cv <- ifelse(d1$rel_cv == 0, NA, d1$rel_cv)
d1 <- d1[!is.na(d1$ira) & complete.cases(d1[c("sexo", "vagas", "rel_cv")]), ]
n_na   <- n_original - nrow(d1)
n_base <- nrow(d1)
set.seed(2026)                                      # embaralha as linhas
d1 <- d1[sample(nrow(d1)), ]
rownames(d1) <- NULL
d1$sexo   <- factor(d1$sexo, levels = c("F", "M"))
d1$turno  <- as.factor(d1$turno)
d1$grau   <- as.factor(d1$grau)
d1$setor  <- as.factor(d1$setor)
n_ira0 <- sum(d1$ira == 0, na.rm = TRUE)
n_ira1 <- sum(d1$ira == 1, na.rm = TRUE)
zeros <- d1                      # para a análise dos IRA iguais a 0 (Limitações)
d1 <- d1[d1$ira > 0 & d1$ira < 1, ]
d1 <- droplevels(d1)
# Covariáveis contínuas: candidato/vaga em log e vagas por 100
d1$log_relcv <- log(d1$rel_cv)
d1$vagas100  <- d1$vagas / 100
# Categorias de referência
d1$sexo  <- relevel(d1$sexo,  ref = "F")
d1$turno <- relevel(d1$turno, ref = "I")
d1$grau  <- relevel(d1$grau,  ref = "Bacharelado")
d1$setor <- relevel(d1$setor, ref = "Setor de Tecnologia")
d1$curso <- factor(d1$curso_id)
dados1 <- d1
n <- nrow(dados1)
n_cursos <- length(unique(dados1$curso_id))

cat("Registros originais:", n_original, "| excluídos por ausência:", n_na,
    "| IRA = 0:", n_ira0, "| IRA = 1:", n_ira1,
    "| base final:", n, "estudantes em", n_cursos, "cursos\n")

# Tabela: variáveis do estudo
d <- data.frame(
  Variável = c("IRA", "Sexo", "Turno", "Grau", "Setor", "Vagas", "Candidato/vaga", "Curso"),
  Nível = c("Estudante", "Estudante", "Curso", "Curso", "Curso", "Curso", "Curso", "Curso"),
  Descrição = c("Índice de Rendimento Acadêmico, em (0,1)",
                "Feminino ou masculino",
                "Integral, matutino, noturno ou vespertino",
                "Bacharelado, licenciatura, tecnológico ou ABI",
                paste(nlevels(dados1$setor), "setores acadêmicos"),
                "Número de vagas oferecidas pelo curso",
                "Relação candidato/vaga no processo seletivo",
                paste("Identificador do curso,", n_cursos, "cursos")),
  `Uso no modelo` = c("Resposta", "Fator (ref.: feminino)", "Fator (ref.: integral)",
                      "Fator (ref.: bacharelado)", "Fator (ref.: Setor de Tecnologia)",
                      "Contínua, dividida por 100", "Contínua, em escala log",
                      "Efeito aleatório (extensão)"),
  check.names = FALSE)
tab(d, "Variáveis utilizadas no estudo.")


# -------------------------------------------------------------------- #
# 2. Análise exploratória ----
# -------------------------------------------------------------------- #
ass_ira <- mean((dados1$ira - mean(dados1$ira))^3) / sd(dados1$ira)^3
cat("Assimetria do IRA:", fmt(ass_ira), "\n")

# Figura: distribuição do IRA (histograma e boxplot)
p1 <- ggplot(dados1, aes(ira)) +
  geom_histogram(bins = 40, fill = cor_az, color = "white", linewidth = 0.2) +
  labs(x = "IRA", y = "Frequência")
p2 <- ggplot(dados1, aes(x = ira, y = "")) +
  geom_boxplot(fill = cor_az, alpha = 0.55, outlier.alpha = 0.1, outlier.size = 0.4) +
  labs(x = "IRA", y = NULL)
fig("ira", p1 + p2 + plot_layout(widths = c(1.5, 1)), h = 2.4)

# Correlação de Spearman do IRA com as covariáveis contínuas
rho_rel <- cor.test(dados1$ira, dados1$rel_cv, method = "spearman", exact = FALSE)
rho_vag <- cor.test(dados1$ira, dados1$vagas, method = "spearman", exact = FALSE)
cat("Spearman IRA x candidato/vaga:", fmt(rho_rel$estimate),
    "| IRA x vagas:", fmt(rho_vag$estimate), "\n")

# Tabela: média e EP do IRA por categoria, com teste de Kruskal-Wallis
linha_var <- function(x, nome, rotulos = NULL) {
  g <- split(dados1$ira, x)
  d <- data.frame(Variável = c(nome, rep("", length(g) - 1)),
                  Categoria = if (is.null(rotulos)) names(g) else rotulos[names(g)],
                  n = sapply(g, length),
                  `%` = 100 * sapply(g, length) / n,
                  Média = sapply(g, mean),
                  EP = sapply(g, function(v) sd(v) / sqrt(length(v))),
                  `p-valor` = c(fp(kruskal.test(dados1$ira, x)$p.value),
                                rep("", length(g) - 1)),
                  check.names = FALSE)
  rownames(d) <- NULL; d
}
quartis <- function(v, dig = 2) {
  q <- unique(quantile(v, 0:4 / 4))
  cut(v, q, include.lowest = TRUE, dig.lab = 4,
      labels = paste(fmt(head(q, -1), dig), "a", fmt(q[-1], dig)))
}
rot_sexo  <- c(F = "Feminino", M = "Masculino")
rot_turno <- c(I = "Integral", M = "Matutino", N = "Noturno", T = "Vespertino")
td <- rbind(
  data.frame(Variável = "IRA (geral)", Categoria = "", n = n, `%` = 100,
             Média = mean(dados1$ira), EP = sd(dados1$ira) / sqrt(n),
             `p-valor` = "", check.names = FALSE),
  linha_var(dados1$sexo, "Sexo", rot_sexo),
  linha_var(dados1$turno, "Turno", rot_turno),
  linha_var(dados1$grau, "Grau"),
  linha_var(factor(dados1$setor, levels = sort(levels(dados1$setor))), "Setor"),
  linha_var(quartis(dados1$vagas, 0), "Vagas (quartis)"),
  linha_var(quartis(dados1$rel_cv, 2), "Candidato/vaga (quartis)"))
td$n <- fmt(td$n, 0); td$`%` <- fmt(td$`%`, 1)
tab(td, "Média e erro-padrão (EP) do IRA por categoria das covariáveis e p-valor do teste de Kruskal-Wallis.",
    digits = c(0, 0, 0, 0, 3, 4, 0))

# Figura: IRA por sexo, turno e grau
g_box <- function(x, rot, titulo) {
  d <- data.frame(cat = factor(if (is.null(rot)) as.character(x) else rot[as.character(x)]),
                  ira = dados1$ira)
  d$cat <- reorder(d$cat, d$ira, median)
  ggplot(d, aes(cat, ira)) +
    geom_boxplot(fill = cor_az, alpha = 0.55, outlier.shape = NA, width = 0.6) +
    labs(x = NULL, y = "IRA", title = titulo) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))
}
fig("sexo_turno_grau",
    g_box(dados1$sexo, rot_sexo, "Sexo") | g_box(dados1$turno, rot_turno, "Turno") |
      g_box(dados1$grau, NULL, "Grau"), h = 2.4)

# Figura: IRA por setor, ordenado pela mediana
d <- data.frame(cat = reorder(dados1$setor, dados1$ira, median), ira = dados1$ira)
fig("setor", ggplot(d, aes(ira, cat)) +
      geom_boxplot(fill = cor_az, alpha = 0.55, outlier.shape = NA) +
      labs(x = "IRA", y = NULL), h = 3.0)

# Correlação intraclasse (ICC) do logito do IRA entre cursos (ANOVA):
# mede quanto da variabilidade se deve ao curso
z  <- qlogis(dados1$ira); gc <- dados1$curso
nj <- table(gc); kc <- length(nj); N <- length(z)
mj <- tapply(z, gc, mean)
msb <- sum(nj * (mj - mean(z))^2) / (kc - 1)
msw <- sum((z - mj[as.character(gc)])^2) / (N - kc)
n0  <- (N - sum(nj^2) / N) / (kc - 1)
s2b <- (msb - msw) / n0
icc <- s2b / (s2b + msw)
cat("Correlação intraclasse (curso):", fmt(icc), "\n")
dc <- data.frame(curso = names(nj), n = as.integer(nj),
                 mediana = as.numeric(tapply(dados1$ira, gc, median)[names(nj)]),
                 setor = as.character(dados1$setor[match(names(nj), as.character(gc))]))
dc <- dc[dc$n >= 30, ]
amp_set <- tapply(dc$mediana, dc$setor, function(x) if (length(x) > 1) diff(range(x)) else NA)

# Figura: densidade bidimensional do IRA x vagas e x candidato/vaga
g_hex <- function(v, xlab, logx = FALSE) {
  g <- ggplot(data.frame(x = v, ira = dados1$ira), aes(x, ira)) +
    geom_hex(bins = 35) +
    scale_fill_gradient(low = cor_cl, high = cor_az, name = "Contagem") +
    geom_smooth(method = "gam", formula = y ~ s(x), color = cor_lj,
                se = FALSE, linewidth = 0.8) +
    labs(x = xlab, y = "IRA")
  if (logx) g + scale_x_log10() else g
}
fig("vagas_candidato_vaga",
    (g_hex(dados1$vagas, "Vagas") | g_hex(dados1$rel_cv, "Candidato/vaga (escala log)", TRUE)) +
      plot_layout(guides = "collect"), h = 2.6)

# Figura: IRA mediano de cada curso (>= 30 estudantes) por setor
fig("cursos", ggplot(dc, aes(mediana, reorder(setor, mediana, median))) +
      geom_point(aes(size = n), color = cor_az, alpha = 0.55) +
      scale_size_area(max_size = 3.5, guide = "none") +
      labs(x = "IRA mediano do curso", y = NULL), h = 3.2)


# -------------------------------------------------------------------- #
# 3. Família Johnson SB (não existe no gamlss; implementada aqui) ----
# -------------------------------------------------------------------- #
SB <- function(mu.link = "identity", sigma.link = "log") {
  mstats <- checklink("mu.link", "SB", substitute(mu.link), c("identity", "own"))
  dstats <- checklink("sigma.link", "SB", substitute(sigma.link),
                      c("log", "identity", "own"))
  structure(list(
    family = c("SB", "Johnson SB"),
    parameters = list(mu = TRUE, sigma = TRUE), nopar = 2, type = "Continuous",
    mu.link = as.character(substitute(mu.link)),
    sigma.link = as.character(substitute(sigma.link)),
    mu.linkfun = mstats$linkfun, sigma.linkfun = dstats$linkfun,
    mu.linkinv = mstats$linkinv, sigma.linkinv = dstats$linkinv,
    mu.dr = mstats$mu.eta, sigma.dr = dstats$mu.eta,
    dldm    = function(y, mu, sigma) -(mu + sigma * log(y / (1 - y))),
    d2ldm2  = function(y, mu, sigma) rep(-1, length(y)),
    dldd    = function(y, mu, sigma) {
      l <- log(y / (1 - y)); 1 / sigma - (mu + sigma * l) * l },
    d2ldd2  = function(y, mu, sigma) -(2 + mu^2) / sigma^2,
    d2ldmdd = function(y, mu, sigma) mu / sigma,
    G.dev.incr = function(y, mu, sigma, ...) -2 * dSB(y, mu, sigma, log = TRUE),
    rqres = expression(rqres(pfun = "pSB", type = "Continuous",
                             y = y, mu = mu, sigma = sigma)),
    mu.initial = expression(
      mu <- rep(-mean(log(y / (1 - y))) / sd(log(y / (1 - y))), length(y))),
    sigma.initial = expression(sigma <- rep(1 / sd(log(y / (1 - y))), length(y))),
    mu.valid = function(mu) TRUE, sigma.valid = function(sigma) all(sigma > 0),
    y.valid = function(y) all(y > 0 & y < 1)
  ), class = c("gamlss.family", "family"))
}
dSB <- function(x, mu = 0, sigma = 1, log = FALSE) {
  l <- log(x / (1 - x))
  ld <- log(sigma) - log(x) - log(1 - x) + dnorm(mu + sigma * l, log = TRUE)
  if (log) ld else exp(ld)
}
pSB <- function(q, mu = 0, sigma = 1, lower.tail = TRUE, log.p = FALSE)
  pnorm(mu + sigma * log(q / (1 - q)), lower.tail = lower.tail, log.p = log.p)
qSB <- function(p, mu = 0, sigma = 1, lower.tail = TRUE, log.p = FALSE)
  plogis((qnorm(p, lower.tail = lower.tail, log.p = log.p) - mu) / sigma)
rSB <- function(n, mu = 0, sigma = 1) qSB(runif(n), mu, sigma)


# -------------------------------------------------------------------- #
# 4. Funções auxiliares de ajuste ----
# -------------------------------------------------------------------- #
form <- function(termos, resposta = "") {
  rhs <- if (length(termos) == 0) "1" else paste(termos, collapse = " + ")
  as.formula(paste(resposta, "~", rhs))
}
# Ajuste; na GB1, nu e tau ficam FIXOS (são estimados por perfil, abaixo).
# 'ini' fornece valores iniciais de mu e sigma (aquecimento).
ajusta <- function(t_mu, t_sigma, familia, nu = NULL, tau = NULL, ini = NULL,
                   dat = dados1) {
  ctl <- gamlss.control(trace = FALSE, n.cyc = 200)
  if (is.null(nu)) {
    m <- gamlss(form(t_mu, "ira"), sigma.formula = form(t_sigma),
                family = familia, data = dat, control = ctl)
    m$n_fixos <- 0
  } else {
    m <- gamlss(form(t_mu, "ira"), sigma.formula = form(t_sigma),
                family = familia, data = dat,
                mu.start = if (!is.null(ini)) fitted(ini, "mu"),
                sigma.start = if (!is.null(ini)) fitted(ini, "sigma"),
                nu.start = nu, nu.fix = TRUE, tau.start = tau, tau.fix = TRUE,
                control = ctl)
    m$n_fixos <- 2
  }
  m
}
# Grava na chamada do modelo as fórmulas e valores reais: funções como
# vcov() reavaliam essa chamada.
arruma_call <- function(m, t_mu, t_sigma) {
  m$call$formula       <- form(t_mu, "ira")
  m$call$sigma.formula <- form(t_sigma)
  m$call$family        <- as.name(m$family[1])
  m$call$data          <- quote(dados1)
  m$call$mu.start      <- NULL
  m$call$sigma.start   <- NULL
  if ("nu" %in% m$parameters && m$n_fixos > 0) {
    m$call$nu.start  <- fitted(m, "nu")[1]
    m$call$tau.start <- fitted(m, "tau")[1]
  }
  m
}
# Verossimilhança perfilada para (nu, tau) da GB1: otimiza log(nu) e
# log(tau) por Nelder-Mead, reajustando mu e sigma a cada passo
perfil_gb1 <- function(t_mu, t_sigma, inicio, dat = dados1) {
  ref <- ajusta(t_mu, t_sigma, GB1, exp(inicio[1]), exp(inicio[2]), dat = dat)
  dev <- function(p) deviance(ajusta(t_mu, t_sigma, GB1, exp(p[1]), exp(p[2]), ref, dat))
  op <- optim(inicio, dev, method = "Nelder-Mead",
              control = list(reltol = 1e-6, maxit = 60))
  m <- ajusta(t_mu, t_sigma, GB1, exp(op$par[1]), exp(op$par[2]), ref, dat)
  list(modelo = m, log_par = op$par, nu = exp(op$par[1]), tau = exp(op$par[2]))
}
# Graus de liberdade contam nu e tau fixos; AIC/BIC calculados com eles
gl     <- function(m) m$df.fit + m$n_fixos
loglik <- function(m) -deviance(m) / 2
crit   <- function(m, k = 2) deviance(m) + k * gl(m)
# Momentos dos resíduos quantílicos (normal padrão: 0, 1, 0, 3, Filliben ~ 1)
momentos <- function(r) {
  r <- r[is.finite(r)]
  c(Média = mean(r), Variância = var(r),
    Assimetria = mean((r - mean(r))^3) / sd(r)^3,
    Curtose = mean((r - mean(r))^4) / sd(r)^4,
    Filliben = cor(sort(r), qnorm(ppoints(length(r)))))
}
ffun <- function(m, tipo) get(paste0(tipo, m$family[1]))
todos <- c("sexo", "turno", "grau", "setor", "vagas100", "log_relcv")


# -------------------------------------------------------------------- #
# 5. Ajuste dos oito modelos ----
# Quatro distribuições (Beta, Logito-Normal, Johnson SB, GB1) x duas
# especificações: P (covariáveis só em mu) e PD (em mu e sigma).
# -------------------------------------------------------------------- #
mods <- guarda("modelos_2par", list(
  "Beta"          = ajusta(todos, todos, BE),
  "Logito-Normal" = ajusta(todos, todos, LOGITNO),
  "Johnson SB"    = ajusta(todos, todos, SB)))
gb1 <- guarda("modelo_gb1", {
  pf <- perfil_gb1(todos, todos, c(4.7, -0.65))
  list(modelo = pf$modelo, pf = pf[c("log_par", "nu", "tau")])
})
mods[["GB1"]] <- gb1$modelo
pf_comp <- gb1$pf

# Especificação P: covariáveis só em mu (sigma constante)
mods_p <- guarda("modelos_2par_mu", list(
  "Beta"          = ajusta(todos, character(0), BE),
  "Logito-Normal" = ajusta(todos, character(0), LOGITNO),
  "Johnson SB"    = ajusta(todos, character(0), SB)))
gb1_p <- guarda("modelo_gb1_mu", {
  pf <- perfil_gb1(todos, character(0), c(4.7, -0.65))
  list(modelo = pf$modelo, pf = pf[c("log_par", "nu", "tau")])
})
mods_p[["GB1"]] <- gb1_p$modelo

fams <- c("Beta", "Logito-Normal", "Johnson SB", "GB1")
mods8 <- c(setNames(mods_p[fams], paste(fams, "(P)")),
           setNames(mods[fams],   paste(fams, "(PD)")))
info <- data.frame(Família = rep(fams, 2),
                   Preditor = rep(c("P", "PD"), each = 4),
                   gl = sapply(mods8, gl), logLik = sapply(mods8, loglik),
                   AIC = sapply(mods8, crit), BIC = sapply(mods8, crit, k = log(n)),
                   t(sapply(mods8, function(m) momentos(resid(m)))),
                   check.names = FALSE)
rownames(info) <- NULL
v <- function(fam, col, pred = "PD") info[[col]][info$Família == fam & info$Preditor == pred]
dois <- info$Família != "GB1"

# Tabela: comparação dos oito modelos (ordenados pelo BIC)
d <- info[order(info$BIC), c("Família", "Preditor", "gl", "logLik", "AIC", "BIC",
                              "Assimetria", "Curtose", "Filliben")]
d <- rbind(d, data.frame(Família = "Referência (normal padrão)", Preditor = "", gl = NA,
                         logLik = NA, AIC = NA, BIC = NA, Assimetria = 0, Curtose = 3,
                         Filliben = 1, check.names = FALSE))
tab(d, "Comparação dos oito modelos, ordenados pelo BIC: especificação do preditor (P: covariáveis só em mu; PD: covariáveis em mu e sigma), graus de liberdade (gl), log-verossimilhança, AIC, BIC e medidas dos resíduos quantílicos.",
    digits = c(0, 0, 0, 1, 1, 1, 3, 3, 4))
# Ganho em BIC ao modelar a dispersão (P -> PD), por distribuição
dsig <- sapply(fams, function(f) v(f, "BIC", "P") - v(f, "BIC", "PD"))
print(round(dsig, 1))

# Figura: Q-Q dos resíduos quantílicos dos oito modelos. É o diagnóstico
# central: só a GB1 tem resíduos compatíveis com a normal padrão.
dq <- do.call(rbind, lapply(seq_along(mods8), function(i) {
  r <- sort(resid(mods8[[i]])); r <- r[is.finite(r)]
  j <- unique(round(seq(1, length(r), length.out = 3000)))
  data.frame(Família = info$Família[i], Preditor = info$Preditor[i],
             teo = qnorm(ppoints(length(r)))[j], obs = r[j])
}))
dq$Família <- factor(dq$Família, levels = fams)
fig("qq_oito_modelos", ggplot(dq, aes(teo, obs)) +
      geom_point(color = cor_az, size = 0.4, alpha = 0.6) +
      geom_abline(slope = 1, intercept = 0, color = cor_lj, linewidth = 0.6) +
      facet_grid(Preditor ~ Família) +
      coord_cartesian(xlim = c(-4.3, 4.3), ylim = c(-7, 4.3)) +
      labs(x = "Quantis teóricos (normal padrão)", y = "Resíduos"), h = 3.2)

# Figura: IRA observado x simulado de cada distribuição (especificação PD)
simula <- function(m) {
  p <- setNames(lapply(m$parameters, function(k) fitted(m, k)), m$parameters)
  do.call(ffun(m, "r"), c(list(n), p))
}
set.seed(2026)
ds <- do.call(rbind, lapply(names(mods), function(nm) rbind(
  data.frame(Modelo = nm, fonte = "Observado", ira = dados1$ira),
  data.frame(Modelo = nm, fonte = "Simulado", ira = simula(mods[[nm]])))))
ds$Modelo <- factor(ds$Modelo, levels = names(mods))
fig("observado_simulado", ggplot(ds, aes(ira, color = fonte)) +
      geom_density(linewidth = 0.6, adjust = 1.2) +
      scale_color_manual(values = c("black", cor_az)) +
      facet_wrap(~ Modelo, nrow = 1) + coord_cartesian(xlim = c(0, 1)) +
      scale_x_continuous(breaks = c(0, 0.5, 1)) +
      labs(x = "IRA", y = "Densidade", color = NULL), h = 2.4)


# -------------------------------------------------------------------- #
# 6. Seleção de covariáveis (GB1) ----
# Seleção regressiva pelo BIC: primeiro em mu, depois em sigma; ao final,
# nu e tau são reestimados por perfil no modelo selecionado.
# -------------------------------------------------------------------- #
sel <- guarda("selecao", {
  nu0 <- pf_comp$nu; tau0 <- pf_comp$tau
  aj <- function(tm, ts, ini) ajusta(tm, ts, GB1, nu0, tau0, ini)
  passo <- function(par, tm, ts, ini) {
    modelo <- aj(tm, ts, ini); hist <- list()
    repeat {
      at <- if (par == "mu") tm else ts
      if (length(at) == 0) break
      b0 <- crit(modelo, log(n))
      tb <- data.frame(termo = at, dBIC = NA_real_, p = NA_real_)
      red <- vector("list", length(at))
      for (i in seq_along(at)) {
        nv <- setdiff(at, at[i])
        red[[i]] <- if (par == "mu") aj(nv, ts, modelo) else aj(tm, nv, modelo)
        tb$dBIC[i] <- crit(red[[i]], log(n)) - b0
        tb$p[i] <- pchisq(deviance(red[[i]]) - deviance(modelo),
                          df = gl(modelo) - gl(red[[i]]), lower.tail = FALSE)
      }
      j <- which.min(tb$dBIC)
      sai <- if (tb$dBIC[j] < 0) at[j] else NA
      hist[[length(hist) + 1]] <- list(tab = tb, removido = sai)
      if (is.na(sai)) break
      modelo <- red[[j]]
      if (par == "mu") tm <- setdiff(tm, sai) else ts <- setdiff(ts, sai)
    }
    list(modelo = modelo, tm = tm, ts = ts, hist = hist)
  }
  s_mu <- passo("mu", todos, todos, mods[["GB1"]])
  s_sg <- passo("sigma", s_mu$tm, todos, s_mu$modelo)
  list(h_mu = lapply(s_mu$hist, function(h) h[c("tab", "removido")]),
       h_sg = lapply(s_sg$hist, function(h) h[c("tab", "removido")]),
       tm = s_sg$tm, ts = s_sg$ts)
})
fin <- guarda("modelo_final", {
  pf <- perfil_gb1(sel$tm, sel$ts, pf_comp$log_par)
  list(modelo = pf$modelo, pf = pf[c("log_par", "nu", "tau")])
})
sel$final <- fin$modelo
sel$pf    <- fin$pf
m_fin <- sel$final          # <<< MODELO FINAL (GB1, PD) >>>
t_mu  <- sel$tm
t_sg  <- sel$ts
rem_mu <- na.omit(sapply(sel$h_mu, `[[`, "removido"))
rem_sg <- na.omit(sapply(sel$h_sg, `[[`, "removido"))
nomes_t <- c(sexo = "Sexo", turno = "Turno", grau = "Grau", setor = "Setor",
             vagas100 = "Vagas", log_relcv = "log(candidato/vaga)")
cat("Termos em mu:", t_mu, "\nTermos em sigma:", t_sg,
    "\nnu =", fmt(sel$pf$nu), "| tau =", fmt(sel$pf$tau), "\n")

# Tabela: primeira etapa da seleção (Delta BIC ao remover cada termo)
h1 <- sel$h_mu[[1]]$tab; h2 <- sel$h_sg[[1]]$tab
d <- data.frame(Termo = unname(nomes_t[h1$termo]),
                `Delta BIC (mu)` = -h1$dBIC, `p (mu)` = fp(h1$p),
                `Delta BIC (sigma)` = -h2$dBIC[match(h1$termo, h2$termo)],
                `p (sigma)` = fp(h2$p[match(h1$termo, h2$termo)]),
                check.names = FALSE)
tab(d, "Primeira etapa da seleção regressiva pelo BIC no modelo GB1, para os preditores de mu e de sigma.",
    digits = 1)

# Figura: deviance perfilada em log(nu) e log(tau)
prf <- guarda("perfil_curvas", {
  g1 <- sel$pf$log_par[1] + seq(-1.2, 1.2, by = 0.4)
  g2 <- sel$pf$log_par[2] + seq(-0.45, 0.45, by = 0.15)
  list(g1 = g1, g2 = g2,
       d1 = sapply(g1, function(x) deviance(ajusta(t_mu, t_sg, GB1, exp(x), sel$pf$tau, m_fin))),
       d2 = sapply(g2, function(x) deviance(ajusta(t_mu, t_sg, GB1, sel$pf$nu, exp(x), m_fin))))
})
g_pf <- function(x, y, x0, xl) ggplot(data.frame(x, y), aes(x, y)) +
  geom_line(color = cor_az, linewidth = 0.8) + geom_point(color = cor_az, size = 1.2) +
  annotate("point", x = x0, y = deviance(m_fin), color = cor_lj, size = 2.5) +
  labs(x = xl, y = "Deviance")
fig("perfil_nu_tau",
    g_pf(prf$g1, prf$d1, sel$pf$log_par[1], "log(nu)") |
      g_pf(prf$g2, prf$d2, sel$pf$log_par[2], "log(tau)"), h = 1.8)


# -------------------------------------------------------------------- #
# 7. Coeficientes e erros-padrão do modelo final ----
# Erros-padrão: inversa da hessiana da log-verossimilhança em todos os
# parâmetros (coeficientes de mu e sigma, log(nu) e log(tau)), obtida
# numericamente a partir do gradiente analítico da família GB1. (O vcov
# do gamlss não serve aqui, pois nu e tau foram fixados no ajuste.)
# -------------------------------------------------------------------- #
ep_hess <- function(m) {
  fam <- GB1(); y <- dados1$ira
  Xm <- model.matrix(m, what = "mu"); Xs <- model.matrix(m, what = "sigma")
  km <- ncol(Xm); ks <- ncol(Xs)
  th <- c(coef(m, "mu"), coef(m, "sigma"),
          log(fitted(m, "nu")[1]), log(fitted(m, "tau")[1]))
  parte <- function(th) list(mu = plogis(drop(Xm %*% th[1:km])),
                             s = plogis(drop(Xs %*% th[km + 1:ks])),
                             nu = exp(th[km + ks + 1]), tau = exp(th[km + ks + 2]))
  ll <- function(th) { p <- parte(th); sum(dGB1(y, p$mu, p$s, p$nu, p$tau, log = TRUE)) }
  gr <- function(th) { p <- parte(th)
    c(crossprod(Xm, fam$dldm(y, p$mu, p$s, p$nu, p$tau) * p$mu * (1 - p$mu)),
      crossprod(Xs, fam$dldd(y, p$mu, p$s, p$nu, p$tau) * p$s * (1 - p$s)),
      sum(fam$dldv(y, p$mu, p$s, p$nu, p$tau)) * p$nu,
      sum(fam$dldt(y, p$mu, p$s, p$nu, p$tau)) * p$tau) }
  H <- optimHess(th, ll, gr)
  sqrt(diag(solve(-H)))
}
se <- guarda("erros_padrao", ep_hess(m_fin))
b_mu <- coef(m_fin, "mu"); b_sg <- coef(m_fin, "sigma")
k1 <- length(b_mu); k2 <- length(b_sg)
coefs <- rbind(
  data.frame(par = "mu",    termo = names(b_mu), est = unname(b_mu), ep = unname(se[1:k1])),
  data.frame(par = "sigma", termo = names(b_sg), est = unname(b_sg), ep = unname(se[k1 + 1:k2])),
  data.frame(par = c("nu", "tau"), termo = "(Intercept)",
             est = log(c(sel$pf$nu, sel$pf$tau)), ep = unname(se[k1 + k2 + 1:2])))
coefs$z <- coefs$est / coefs$ep
coefs$p <- 2 * pnorm(-abs(coefs$z))
rot_termo <- function(t) {
  t <- sub("^\\(Intercept\\)$", "Intercepto", t)
  t <- sub("^sexoM$", "Sexo: masculino", t)
  for (k in names(rot_turno)) t <- sub(paste0("^turno", k, "$"), paste("Turno:", tolower(rot_turno[k])), t)
  t <- sub("^grau", "Grau: ", t); t <- sub("^setor", "", t)
  t <- sub("^vagas100$", "Vagas (por 100)", t)
  sub("^log_relcv$", "log(candidato/vaga)", t)
}
cm <- function(t, par = "mu") coefs$est[coefs$par == par & coefs$termo == t]

# Rótulos e linhas de referência para os gráficos de coeficientes
niveis <- list(sexo = levels(dados1$sexo), turno = levels(dados1$turno),
               grau = levels(dados1$grau), setor = levels(dados1$setor))
rot_nivel <- function(var, lv) switch(var, sexo = rot_sexo[lv], turno = rot_turno[lv], lv)
grupo_rot <- c(sexo = "Sexo", turno = "Turno", grau = "Grau", setor = "Setor",
               cont = "Contínuas")
monta_coef <- function(par, termos) {
  cf <- coefs[coefs$par == par & coefs$termo != "(Intercept)", ]
  out <- list()
  for (v in intersect(c("sexo", "turno", "grau", "setor"), termos)) {
    lv <- niveis[[v]]
    est <- c(0, cf$est[match(paste0(v, lv[-1]), cf$termo)])
    ep  <- c(NA, cf$ep[match(paste0(v, lv[-1]), cf$termo)])
    out[[v]] <- data.frame(grupo = grupo_rot[[v]],
                           rotulo = c(paste(rot_nivel(v, lv[1]), "(ref.)"),
                                      unname(sapply(lv[-1], function(x) rot_nivel(v, x)))),
                           est = est, ep = ep, ref = c(TRUE, rep(FALSE, length(lv) - 1)))
  }
  cont <- intersect(c("vagas100", "log_relcv"), termos)
  if (length(cont) > 0)
    out$cont <- data.frame(grupo = "Contínuas",
                           rotulo = c(vagas100 = "Vagas (por 100)",
                                      log_relcv = "log(candidato/vaga)")[cont],
                           est = cf$est[match(cont, cf$termo)],
                           ep = cf$ep[match(cont, cf$termo)], ref = FALSE)
  d <- do.call(rbind, out)
  d$grupo <- factor(d$grupo, levels = intersect(grupo_rot, unique(d$grupo)))
  # dentro de cada grupo: referência primeiro, depois as demais pelo coeficiente
  d$ordem <- ave(ifelse(d$ref, Inf, d$est), d$grupo, FUN = function(x) rank(x, ties.method = "first"))
  d$rotulo <- factor(paste(d$grupo, d$rotulo, sep = "::"),
                     levels = rev(paste(d$grupo, d$rotulo, sep = "::")[order(d$grupo, -d$ordem)]))
  d
}
g_coef <- function(d, xlab) {
  ggplot(d, aes(est, rotulo)) +
    geom_vline(xintercept = 0, color = "grey55", linetype = "dashed") +
    geom_errorbarh(data = d[!d$ref, ], aes(xmin = est - 1.96 * ep, xmax = est + 1.96 * ep),
                   height = 0, color = cor_az, linewidth = 0.6) +
    geom_point(data = d[!d$ref, ], color = cor_az, size = 1.6) +
    geom_point(data = d[d$ref, ], color = cor_lj, size = 2, shape = 21,
               fill = "white", stroke = 1.1) +
    scale_y_discrete(labels = function(x) sub("^.*::", "", x)) +
    facet_grid(grupo ~ ., scales = "free_y", space = "free_y") +
    labs(x = xlab, y = NULL) +
    theme(strip.text.y = element_text(angle = 0, hjust = 0),
          axis.text.y = element_text(size = 7))
}


# -------------------------------------------------------------------- #
# 8. Diagnóstico do modelo final ----
# -------------------------------------------------------------------- #
# Figura (gráfico base do R, 4 painéis): resíduos quantílicos
r <- resid(m_fin); ok <- is.finite(r); r <- r[ok]
pf_fit <- list(mu = fitted(m_fin, "mu"), sigma = fitted(m_fin, "sigma"),
               nu = sel$pf$nu, tau = sel$pf$tau)
aj <- do.call(qGB1, c(list(0.5), pf_fit))[ok]
mf <- momentos(r)
print(round(mf, 4))
cp <- adjustcolor(cor_az, alpha.f = 0.12)
graf_diag <- function() {
  op <- par(mfrow = c(2, 2), mar = c(3.8, 3.8, 2.2, 0.8), mgp = c(2.2, 0.6, 0),
            las = 1, cex = 0.75, cex.main = 1, font.main = 2, bty = "l", tcl = -0.3)
  on.exit(par(op))
  plot(aj, r, pch = 16, cex = 0.25, col = cp, ylim = c(-4.5, 4.5),
       xlab = "IRA mediano ajustado", ylab = "Resíduo quantílico", main = "(a)")
  abline(h = 0, col = cor_lj, lwd = 2); abline(h = c(-3, 3), col = "grey60", lty = 2)
  lines(lowess(aj, r, f = 0.3), col = "grey20", lwd = 1.3)
  plot(seq_along(r), r, pch = 16, cex = 0.25, col = cp, ylim = c(-4.5, 4.5),
       xlab = "Índice", ylab = "Resíduo quantílico", main = "(b)")
  abline(h = 0, col = cor_lj, lwd = 2); abline(h = c(-3, 3), col = "grey60", lty = 2)
  hist(r, breaks = 60, freq = FALSE, col = cor_cl, border = "white", xlim = c(-4.5, 4.5),
       ylim = c(0, 0.45), xlab = "Resíduo quantílico", ylab = "Densidade", main = "(c)")
  lines(density(r), col = cor_az, lwd = 2)
  curve(dnorm(x), add = TRUE, col = cor_lj, lwd = 2, lty = 2)
  legend("topright", c("Resíduos", "N(0, 1)"), col = c(cor_az, cor_lj), lwd = 2,
         lty = c(1, 2), bty = "n", cex = 0.9)
  j <- unique(round(seq(1, length(r), length.out = 5000)))
  plot(qnorm(ppoints(length(r)))[j], sort(r)[j], pch = 16, cex = 0.35,
       col = adjustcolor(cor_az, 0.5), xlim = c(-4.5, 4.5), ylim = c(-4.5, 4.5),
       xlab = "Quantis teóricos", ylab = "Quantis dos resíduos", main = "(d)")
  abline(0, 1, col = cor_lj, lwd = 2)
}
graf_diag()
n_fig <- n_fig + 1
png(file.path(pasta_fig, sprintf("figura_%02d_diagnostico_final.png", n_fig)),
    width = 6.3, height = 3.5, units = "in", res = 220)
graf_diag()
dev.off()


# -------------------------------------------------------------------- #
# 9. Extensões: splines, interações e efeito aleatório de curso ----
# Cada extensão é comparada ao modelo final por Delta AIC/BIC.
# O efeito aleatório de curso em mu trata o aninhamento alunos-cursos.
# -------------------------------------------------------------------- #
nu_f <- sel$pf$nu; tau_f <- sel$pf$tau
com_spline <- function(t) {
  t[t == "vagas100"]  <- "ns(vagas100, df = 4)"
  t[t == "log_relcv"] <- "ns(log_relcv, df = 4)"
  t
}
resume <- function(m) c(dgl = gl(m) - gl(m_fin), dAIC = crit(m) - crit(m_fin),
                        dBIC = crit(m, log(n)) - crit(m_fin, log(n)),
                        momentos(resid(m)))
ext <- guarda("extensoes", list(
  "Splines (vagas e candidato/vaga)" = resume(ajusta(com_spline(t_mu), com_spline(t_sg), GB1, nu_f, tau_f, m_fin)),
  "Interação sexo x setor" = resume(ajusta(c(t_mu, "sexo:setor"), t_sg, GB1, nu_f, tau_f, m_fin)),
  "Interação sexo x grau"  = resume(ajusta(c(t_mu, "sexo:grau"),  t_sg, GB1, nu_f, tau_f, m_fin)),
  "Interação sexo x turno" = resume(ajusta(c(t_mu, "sexo:turno"), t_sg, GB1, nu_f, tau_f, m_fin))))
mis <- guarda("misto", {
  m <- ajusta(c(t_mu, "random(curso)"), t_sg, GB1, nu_f, tau_f, m_fin)
  re <- getSmo(m)
  list(res = resume(m), sigb = re$sigb, edf = re$edf, b = re$coef,
       coef_mu = coef(m, "mu"), coef_sg = coef(m, "sigma"))
})
ext[["Efeito aleatório de curso em mu"]] <- mis$res

# Tabela: extensões do preditor
d <- data.frame(Extensão = names(ext), t(sapply(ext, function(x)
  x[c("dgl", "dAIC", "dBIC", "Assimetria", "Curtose")])), check.names = FALSE)
names(d) <- c("Extensão", "Delta gl", "Delta AIC", "Delta BIC", "Assimetria", "Curtose")
tab(d, "Extensões do preditor do modelo GB1 (PD): variação dos graus de liberdade, do AIC e do BIC em relação ao modelo base e medidas dos resíduos quantílicos.",
    digits = c(0, 1, 1, 1, 3, 3))
de <- function(nm, col) ext[[nm]][[col]]
# Coeficientes de mu com e sem efeito de curso: quais trocam de sinal
cfix <- coef(m_fin, "mu"); cmis <- mis$coef_mu[names(cfix)]
troca <- names(cfix)[-1][sign(cfix[-1]) != sign(cmis[-1])]
cor_mis <- cor(cfix[-1], cmis[-1])
cat("Termos que trocam de sinal com o efeito de curso:", troca,
    "\nCorrelação dos coeficientes (sem x com efeito):", fmt(cor_mis), "\n")
ira_b <- function(desl) {   # IRA mediano médio com o curso deslocado em desl
  p <- list(mu = plogis(qlogis(fitted(m_fin, "mu")) + desl),
            sigma = fitted(m_fin, "sigma"), nu = nu_f, tau = tau_f)
  mean(do.call(qGB1, c(list(0.5), p)))
}

# Figura: coeficientes de mu sem x com efeito aleatório de curso
dm <- data.frame(termo = rot_termo(names(cfix))[-1], fixo = cfix[-1], misto = cmis[-1])
dm$termo <- factor(dm$termo, levels = dm$termo[order(dm$fixo)])
fig("misto", ggplot(dm, aes(y = termo)) +
      geom_vline(xintercept = 0, color = "grey55", linetype = "dashed") +
      geom_segment(aes(x = fixo, xend = misto, yend = termo), color = "grey70") +
      geom_point(aes(x = fixo, color = "Sem efeito de curso"), size = 1.8) +
      geom_point(aes(x = misto, color = "Com efeito de curso"), size = 1.8) +
      scale_color_manual(values = c("Sem efeito de curso" = cor_az, "Com efeito de curso" = cor_lj)) +
      labs(x = "Coeficiente de mu (escala logit)", y = NULL, color = NULL) +
      theme(axis.text.y = element_text(size = 7)), h = 4.2)


# -------------------------------------------------------------------- #
# 10. Efeitos na posição: o que eleva o IRA ----
# Efeito médio padronizado: todos os estudantes recebem a categoria (ou
# o valor) e calcula-se a média dos quantis previstos do IRA. Isso
# traduz os coeficientes (escala logit) para a escala do IRA.
# -------------------------------------------------------------------- #
xlev <- lapply(dados1[c("sexo", "turno", "grau", "setor")], levels)
lin_pred <- function(termos, nd, par) {
  tt <- delete.response(terms(form(termos, "ira")))
  X  <- model.matrix(tt, model.frame(tt, nd, xlev = xlev))
  b  <- coef(m_fin, par)[colnames(X)]; b[is.na(b)] <- 0
  drop(X %*% b)
}
pars_nd <- function(nd) list(mu = plogis(lin_pred(t_mu, nd, "mu")),
                             sigma = plogis(lin_pred(t_sg, nd, "sigma")),
                             nu = sel$pf$nu, tau = sel$pf$tau)
resumo_nd <- function(nd) {
  p <- pars_nd(nd)
  q <- function(pr) mean(do.call(qGB1, c(list(pr), p)))
  c(q25 = q(0.25), q50 = q(0.5), q75 = q(0.75),
    p05 = mean(do.call(pGB1, c(list(0.5), p))))
}
ef <- guarda("efeitos", {
  out <- list()
  for (v in c("sexo", "turno", "grau", "setor")) for (lv in niveis[[v]]) {
    nd <- dados1; nd[[v]] <- factor(lv, levels = niveis[[v]])
    out[[length(out) + 1]] <- data.frame(var = v, nivel = lv, t(resumo_nd(nd)))
  }
  cats <- do.call(rbind, out)
  grade <- function(var, x) do.call(rbind, lapply(x, function(val) {
    nd <- dados1; nd[[var]] <- val; data.frame(x = val, t(resumo_nd(nd))) }))
  list(cats = cats,
       rel = grade("log_relcv", log(quantile(dados1$rel_cv, seq(0.02, 0.98, length.out = 25)))),
       vag = grade("vagas100", seq(quantile(dados1$vagas100, 0.02),
                                   quantile(dados1$vagas100, 0.98), length.out = 25)))
})
cats <- ef$cats
cats$ref <- ave(cats$q50, cats$var, FUN = function(x) x[1])
cats$dif <- cats$q50 - cats$ref
cats$aiq <- cats$q75 - cats$q25
g <- function(var, nv, col = "dif") cats[[col]][cats$var == var & cats$nivel == nv]
cs <- cats[cats$var == "setor", ]

# Figura: coeficientes de mu do modelo final, IC 95%
d_mu <- monta_coef("mu", t_mu)
fig("coef_mu", g_coef(d_mu, "Coeficiente de mu (escala logit)"), h = 4.4)

# Posição (1 = maior IRA) de cada categoria: média descritiva x mediana ajustada
pos_d <- function(v) rank(-tapply(dados1$ira, dados1[[v]], mean))
pos_a <- function(v) { x <- cats[cats$var == v, ]; setNames(rank(-x$q50), x$nivel) }
po <- function(v, lv) paste0(pos_d(v)[[lv]], "ª para a ", pos_a(v)[[lv]], "ª")
rho_set <- cor(pos_d("setor")[cs$nivel], pos_a("setor")[cs$nivel], method = "spearman")
med_rc <- function(v, lv) median(dados1$rel_cv[dados1[[v]] == lv])
p_tur  <- function(g, t) mean(dados1$turno[dados1$grau == g] %in% t)
p_int  <- function(st) mean(dados1$turno[dados1$setor == st] == "I")
nao_rob <- function(st) paste0("setor", st) %in% troca

# Tabela: efeito médio padronizado de cada categoria
d <- cats
d$Variável <- ifelse(duplicated(d$var), "", c(sexo = "Sexo", turno = "Turno",
                                              grau = "Grau", setor = "Setor")[d$var])
d$Categoria <- mapply(function(v, lv) paste0(rot_nivel(v, lv),
                      ifelse(lv == niveis[[v]][1], " (ref.)", "")), d$var, d$nivel)
d <- d[, c("Variável", "Categoria", "q50", "dif", "aiq", "p05")]
names(d) <- c("Variável", "Categoria", "Mediana", "Diferença", "AIQ", "P(IRA < 0,5)")
d$`P(IRA < 0,5)` <- pct(d$`P(IRA < 0,5)`)
tab(d, "Efeito médio padronizado de cada categoria sobre a distribuição prevista do IRA: mediana, diferença da mediana em relação à categoria de referência, amplitude interquartil (AIQ) e probabilidade de IRA inferior a 0,5.",
    digits = c(0, 0, 3, 3, 3, 0))

# Figura: efeito de candidato/vaga e de vagas no IRA previsto
g_ec <- function(d, xlab, tr, logx = FALSE) {
  d$x <- tr(d$x)
  g <- ggplot(d, aes(x)) +
    geom_ribbon(aes(ymin = q25, ymax = q75), fill = cor_cl) +
    geom_line(aes(y = q50), color = cor_az, linewidth = 0.9) +
    labs(x = xlab, y = "IRA previsto")
  if (logx) g + scale_x_log10() else g
}
fig("efeito_continuas",
    g_ec(ef$rel, "Candidato/vaga (escala log)", exp, TRUE) |
      g_ec(ef$vag, "Vagas", function(x) 100 * x), h = 2.4)


# -------------------------------------------------------------------- #
# 11. Efeitos na dispersão: o que torna o rendimento mais desigual ----
# -------------------------------------------------------------------- #
cs_aiq <- cs[order(cs$aiq), ]   # setores do mais homogêneo ao mais disperso
print(cs_aiq[, c("nivel", "q50", "aiq")], row.names = FALSE)

# Figura: coeficientes de sigma do modelo final, IC 95%
fig("coef_sigma", g_coef(monta_coef("sigma", t_sg), "Coeficiente de sigma (escala logit)"),
    h = 4.8)


# -------------------------------------------------------------------- #
# 12. Predição fora da amostra (80% ajuste / 20% teste) ----
# Compara GB1 (PD), com e sem efeito de curso, a um preditor ingênuo.
# -------------------------------------------------------------------- #
pred <- guarda("predicao", {
  set.seed(2026)
  id <- sample(n, round(0.8 * n))   # 80% para ajuste, 20% para teste
  treino <- droplevels(dados1[id, ])
  teste  <- dados1[-id, ]
  teste  <- teste[teste$setor %in% levels(treino$setor) & teste$grau %in% levels(treino$grau) &
                  teste$turno %in% levels(treino$turno), ]
  pf_tr  <- perfil_gb1(t_mu, t_sg, sel$pf$log_par, dat = treino)
  m_tr   <- pf_tr$modelo
  m_trm  <- ajusta(c(t_mu, "random(curso)"), t_sg, GB1, pf_tr$nu, pf_tr$tau, m_tr, treino)
  xl <- lapply(treino[c("sexo", "turno", "grau", "setor")], levels)
  lp <- function(m, termos, par) {
    tt <- delete.response(terms(form(termos, "ira")))
    X  <- model.matrix(tt, model.frame(tt, teste, xlev = xl[intersect(names(xl), termos)]))
    b  <- coef(m, par)[colnames(X)]; b[is.na(b)] <- 0
    drop(X %*% b)
  }
  pars <- function(m, efeito) {
    eta <- lp(m, t_mu, "mu")
    if (efeito) {
      re <- getSmo(m)$coef; cc <- as.character(teste$curso)
      eta <- eta + ifelse(cc %in% names(re), re[cc], 0)
    }
    list(mu = plogis(eta), sigma = plogis(lp(m, t_sg, "sigma")), nu = pf_tr$nu, tau = pf_tr$tau)
  }
  y <- teste$ira
  aval <- function(p) {
    q <- function(pr) do.call(qGB1, c(list(pr), p))
    med <- q(0.5); media <- rowMeans(sapply((1:50 - 0.5) / 50, q))
    c(MAE = mean(abs(y - med)), RMSE = sqrt(mean((y - media)^2)),
      R2 = 1 - sum((y - media)^2) / sum((y - mean(treino$ira))^2),
      A05 = mean(abs(y - med) <= 0.05), A10 = mean(abs(y - med) <= 0.10),
      Cob90 = mean(y >= q(0.05) & y <= q(0.95)),
      LS = mean(do.call(dGB1, c(list(y), p, log = TRUE))),
      A10_baixo = mean(abs(y - med)[y <= 0.4] <= 0.10))
  }
  mi <- median(treino$ira)
  ing <- c(MAE = mean(abs(y - mi)), RMSE = sqrt(mean((y - mean(treino$ira))^2)), R2 = 0,
           A05 = mean(abs(y - mi) <= 0.05), A10 = mean(abs(y - mi) <= 0.10),
           Cob90 = NA, LS = NA, A10_baixo = mean(abs(y - mi)[y <= 0.4] <= 0.10))
  list(n_teste = length(y), n_treino = nrow(treino),
       tab = rbind(ing, aval(pars(m_tr, FALSE)), aval(pars(m_trm, TRUE))))
})
pt <- pred$tab

# Tabela: desempenho fora da amostra
d <- data.frame(Modelo = c("Ingênuo", "GB1 (PD)", "GB1 (PD) com efeito de curso"),
                MAE = pt[, "MAE"], RMSE = pt[, "RMSE"], R2 = pt[, "R2"],
                `Erro até 0,05` = pct(pt[, "A05"]), `Erro até 0,10` = pct(pt[, "A10"]),
                `Cobertura 90%` = ifelse(is.na(pt[, "Cob90"]), "", pct(pt[, "Cob90"])),
                check.names = FALSE)
tab(d, "Desempenho fora da amostra: erro absoluto médio (MAE) e proporção de previsões com erro absoluto de até 0,05 e 0,10, calculados com a mediana prevista; raiz do erro quadrático médio (RMSE) e R2, calculados com a média prevista; e cobertura do intervalo de previsão de 90 por cento. No preditor ingênuo, a previsão é a mediana (MAE e erros) ou a média (RMSE) do IRA na amostra de ajuste. O R2 é o usual fora da amostra, 1 menos a razão entre a soma dos quadrados dos erros do modelo e a soma dos quadrados dos desvios em relação à média da amostra de ajuste, e por isso vale zero para o preditor ingênuo.",
    digits = c(0, 3, 3, 3, 0, 0, 0))
cat("Proporção com erro até 0,10 entre estudantes com IRA <= 0,4:",
    pct(pt[3, "A10_baixo"], 0), "\n")


# -------------------------------------------------------------------- #
# 13. Limitações: registros com IRA igual a 0 ----
# Concentração dos IRA = 0 por setor, turno e grau, e quanto a média
# sobe ao excluí-los.
# -------------------------------------------------------------------- #
zeros$z <- zeros$ira == 0
lz <- function(v, nome, rot = NULL, top = NULL) {
  x <- zeros[[v]]
  d <- data.frame(Variável = nome, Categoria = names(tapply(zeros$z, x, mean)),
                  n = as.vector(table(x)), z = as.vector(tapply(zeros$z, x, sum)),
                  p = as.vector(tapply(zeros$z, x, mean)),
                  dm = as.vector(tapply(zeros$ira[!zeros$z], x[!zeros$z], mean) - tapply(zeros$ira, x, mean)))
  d <- d[order(-d$p), ]
  if (!is.null(top)) d <- head(d, top)
  if (!is.null(rot)) d$Categoria <- rot[d$Categoria]
  d$Variável[-1] <- ""; d
}
tz <- rbind(lz("setor", "Setor", top = 4), lz("turno", "Turno", rot_turno),
            lz("grau", "Grau"))
p0 <- mean(zeros$z)
z_set <- tapply(zeros$z, zeros$setor, mean); z_sexo <- tapply(zeros$z, zeros$sexo, mean)
lit <- "Setor Litoral"
z_cur <- tapply(zeros$z, zeros$curso_id, mean)
cur_lit <- unique(zeros$curso_id[zeros$setor == lit])
n_c95 <- sum(z_cur[as.character(cur_lit)] > 0.95)
dm_lit <- tz$dm[tz$Categoria == lit]
pos_lit <- pos_a("setor")[[lit]]

# Tabela: registros com IRA = 0
d <- tz; d$n <- fmt(d$n, 0); d$z <- fmt(d$z, 0); d$p <- pct(d$p)
names(d) <- c("Variável", "Categoria", "Registros", "IRA = 0", "% IRA = 0", "Variação da média")
tab(d, paste0("Registros com IRA igual a 0 por categoria (setores: os quatro de maior proporção) e aumento do IRA médio ao excluí-los. Geral: ", fmt(100 * p0, 1), " por cento."),
    digits = c(0, 0, 0, 0, 0, 3))


# -------------------------------------------------------------------- #
# 14. Apêndice A: estimativas do modelo final ----
# mu e sigma em escala logit; nu e tau em escala logarítmica.
# -------------------------------------------------------------------- #
d <- data.frame(Parâmetro = ifelse(duplicated(coefs$par), "", coefs$par),
                Termo = rot_termo(coefs$termo), Estimativa = coefs$est,
                EP = coefs$ep, z = coefs$z, `p-valor` = fp(coefs$p), check.names = FALSE)
tab(d, "Estimativas, erros-padrão (EP), estatística z e p-valores dos parâmetros do modelo GB1 final (mu e sigma em escala logit; nu e tau em escala logarítmica).",
    digits = c(0, 0, 3, 3, 2, 0))

cat("\nConcluído:", n_fig, "figuras em", normalizePath(pasta_fig), "e",
    n_tab, "tabelas em", normalizePath(pasta_tab), "\n")
