# =============================================================================
# Hanseníase em MT - (1) observações influentes e (2) padrão espacial
# Rodar com o diretório de trabalho na raiz do projeto ("Seminário final")
# Pacotes: MASS, dplyr, tidyr, ggplot2, ggrepel, patchwork, scales, sf, spdep
# =============================================================================

library(MASS)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggrepel)
library(patchwork)
library(scales)
library(sf)
library(spdep)

set.seed(2026)
dir_out <- "resultados_hanseniase/influencia_espacial"
dir.create(dir_out, showWarnings = FALSE, recursive = TRUE)

# --- Estilo (mesmo dos gráficos do seminário) ---------------------------------
roxo_esc <- "#5B1F7A"; roxo <- "#8E63B5"; magenta <- "#C2185B"
tema <- theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face = "bold", color = roxo_esc, size = 15),
        plot.subtitle = element_text(color = "grey45"),
        axis.title = element_text(color = roxo_esc),
        legend.position = "bottom")
tema_mapa <- tema + theme(axis.text = element_blank(), axis.title = element_blank(),
                          panel.grid = element_blank(), legend.position = "right")
salvar <- function(p, nome, w = 10, h = 6.5)
  ggsave(file.path(dir_out, nome), p, width = w, height = h, dpi = 200, bg = "white")

# =============================================================================
# 0. Dados e modelo final (idêntico ao do seminário)
# =============================================================================
load("Dados/base_tratada_corrigida.RData")
dados <- base_final

vars <- c("pct_0_14", "taxa_alfabetizacao_15mais", "pib_per_capita",
          "pct_esgoto_adequado", "pct_agua_rede_geral", "densidade_hab_km2")
rotulos <- c(pct_0_14 = "População 0-14 anos (%)",
             taxa_alfabetizacao_15mais = "Alfabetização 15+ (%)",
             pib_per_capita = "PIB per capita",
             pct_esgoto_adequado = "Esgotamento adequado (%)",
             pct_agua_rede_geral = "Água da rede geral (%)",
             densidade_hab_km2 = "Densidade (hab/km²)")

z <- as.data.frame(scale(dados[, vars]))
names(z) <- paste0("z_", vars)
dados <- bind_cols(dados, z)

form <- as.formula(paste("frequencia ~", paste(vars, collapse = " + "),
                         "+ offset(log(pop_censo2022))"))
ajusta <- function(df) {
  df[, vars] <- df[, paste0("z_", vars)]   # usa a padronização da base completa
  glm.nb(form, data = df)
}
mod <- ajusta(dados)
n <- nrow(dados); p <- length(coef(mod))

# =============================================================================
# 1. Medidas de influência
# =============================================================================
# Resíduo quantílico aleatorizado (Dunn & Smyth) para a binomial negativa
res_quantil <- function(m) {
  y <- m$y; mu <- fitted(m); th <- m$theta
  a <- pnbinom(y - 1, size = th, mu = mu); b <- pnbinom(y, size = th, mu = mu)
  qnorm(runif(length(y), a, b))
}

diag_inf <- dados %>%
  transmute(municipio = nome_mun, cod_mun, pop = pop_censo2022, observado = frequencia,
            esperado = fitted(mod),
            taxa_100mil = 1e5 * frequencia / pop_censo2022) %>%
  mutate(alavancagem = hatvalues(mod),
         res_quantil = res_quantil(mod),
         res_deviance = residuals(mod, type = "deviance"),
         cook = cooks.distance(mod),
         dffits = influence.measures(mod)$infmat[, "dffit"])

dfb <- as.data.frame(dfbetas(mod))[, -1]          # sem o intercepto
names(dfb) <- paste0("dfbetas_", vars)
diag_inf <- bind_cols(diag_inf, dfb, dados[, paste0("z_", vars)])

lim_cook <- 4 / n; lim_h <- 2 * p / n; lim_dfb <- 2 / sqrt(n); lim_dffits <- 2 * sqrt(p / n)
virg <- function(x, d = 3) formatC(x, format = "f", digits = d, decimal.mark = ",")

# Motivo da influência: alavancagem (covariável extrema) e/ou resíduo grande
diag_inf <- diag_inf %>%
  rowwise() %>%
  mutate(var_extrema = rotulos[vars][which.max(abs(c_across(starts_with("z_"))))],
         valor_z_extremo = c_across(starts_with("z_"))[which.max(abs(c_across(starts_with("z_"))))],
         coef_mais_afetado = rotulos[vars][which.max(abs(c_across(starts_with("dfbetas_"))))],
         maior_dfbetas = c_across(starts_with("dfbetas_"))[which.max(abs(c_across(starts_with("dfbetas_"))))]) %>%
  ungroup() %>%
  mutate(influente = cook > lim_cook,
         alta_alav = alavancagem > lim_h,
         res_grande = abs(res_deviance) > 1.5,
         motivo = case_when(
           influente & alta_alav & res_grande ~ "Alavancagem + resíduo",
           influente & alta_alav ~ "Alavancagem (covariável extrema)",
           influente & res_grande ~ "Resíduo grande (excesso de casos)",
           influente ~ "Combinação moderada",
           TRUE ~ "Não influente"))

tab_inf <- diag_inf %>%
  filter(influente) %>%
  arrange(desc(cook)) %>%
  transmute(municipio, pop, observado, esperado = round(esperado, 1),
            taxa_100mil = round(taxa_100mil, 1),
            alavancagem = round(alavancagem, 3), res_deviance = round(res_deviance, 2),
            cook = round(cook, 3), dffits = round(dffits, 3), var_extrema, z_extremo = round(valor_z_extremo, 1),
            coef_mais_afetado, dfbetas_max = round(maior_dfbetas, 2), motivo)
write.csv(tab_inf, file.path(dir_out, "tabela_influentes.csv"), row.names = FALSE)
write.csv(diag_inf, file.path(dir_out, "diagnostico_influencia_completo.csv"), row.names = FALSE)
print(tab_inf, width = 200)

# --- I1: alavancagem x resíduo (tamanho = Cook) -------------------------------
p_i1 <- ggplot(diag_inf, aes(alavancagem, res_deviance)) +
  geom_hline(yintercept = c(-1.5, 1.5), linetype = 3, color = "grey55") +
  geom_vline(xintercept = lim_h, linetype = 2, color = "grey45") +
  geom_point(aes(size = cook, color = motivo), alpha = .8) +
  geom_text_repel(data = filter(diag_inf, influente), aes(label = municipio),
                  size = 3.3, color = roxo_esc, max.overlaps = 30, seed = 1) +
  scale_size_area(max_size = 14, name = "Distância de Cook") +
  scale_color_manual(values = c("Alavancagem + resíduo" = "black",
                                "Alavancagem (covariável extrema)" = "#E08A00",
                                "Resíduo grande (excesso de casos)" = magenta,
                                "Combinação moderada" = roxo_esc,
                                "Não influente" = "grey70"), name = NULL) +
  labs(title = "Alavancagem vs. resíduo deviance (tamanho do ponto = distância de Cook)",
       x = "Alavancagem (hat)", y = "Resíduo deviance") +
  guides(color = guide_legend(nrow = 2, override.aes = list(size = 4)),
         size = "none") + tema
salvar(p_i1, "I1_alavancagem_residuo.png")

# --- I1b: DFFITS por município -------------------------------------------------
p_i1b <- diag_inf %>%
  mutate(destaque = abs(dffits) > lim_dffits | influente, idx = row_number()) %>%
  ggplot(aes(idx, dffits)) +
  geom_hline(yintercept = c(-lim_dffits, lim_dffits), linetype = 2, color = "grey45") +
  geom_segment(aes(xend = idx, yend = 0), color = roxo, alpha = .6) +
  geom_point(aes(color = destaque), size = 2) +
  geom_text_repel(data = function(x) filter(x, destaque),
                  aes(label = municipio), size = 3.2, color = roxo_esc, seed = 1, max.overlaps = 30) +
  scale_color_manual(values = c(`FALSE` = roxo, `TRUE` = magenta), guide = "none") +
  labs(title = "DFFITS por município (linhas: ±2√(p/n))",
       x = "Município (índice)", y = "DFFITS") + tema
salvar(p_i1b, "I1b_dffits.png")

# --- I2: DFBETAS dos municípios influentes ------------------------------------
dfb_long <- diag_inf %>% filter(influente) %>%
  select(municipio, cook, starts_with("dfbetas_")) %>%
  pivot_longer(starts_with("dfbetas_"), names_to = "coef", values_to = "dfbetas") %>%
  mutate(coef = factor(rotulos[sub("dfbetas_", "", coef)], levels = rotulos)) %>%
  mutate(municipio = reorder(municipio, cook))
p_i2 <- ggplot(dfb_long, aes(coef, municipio, fill = dfbetas)) +
  geom_tile(color = "white") +
  geom_text(aes(label = virg(dfbetas, 2),
                fontface = ifelse(abs(dfbetas) > lim_dfb, "bold", "plain")), size = 3.2) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = magenta, midpoint = 0,
                       name = "DFBETAS") +
  labs(title = "Qual coeficiente cada município desloca?",
       subtitle = sprintf("DFBETAS em erros-padrão; positivo = o município puxa o coeficiente para cima; negrito: |DFBETAS| > 2/√n = %s", virg(lim_dfb, 2)),
       x = NULL, y = NULL) +
  tema + theme(axis.text.x = element_text(angle = 25, hjust = 1), panel.grid = element_blank(),
               legend.position = "right")
salvar(p_i2, "I2_dfbetas_influentes.png", w = 11, h = 6.5)

# --- I3: sensibilidade das estimativas ----------------------------------------
influentes <- diag_inf$municipio[diag_inf$influente]
irr_tab <- function(m, nome) {
  ci <- suppressMessages(confint.default(m))
  tibble(variavel = names(coef(m)), IRR = exp(coef(m)),
         inf = exp(ci[, 1]), sup = exp(ci[, 2]),
         p = summary(m)$coefficients[, 4], modelo = nome) %>%
    filter(variavel != "(Intercept)")
}
mod_sem_vg <- ajusta(filter(dados, nome_mun != "varzea grande"))
mod_sem_inf <- ajusta(filter(dados, !nome_mun %in% influentes))

# alternativa: densidade em log (reduz a alavancagem de Várzea Grande sem descartá-la)
dados_log <- dados %>% mutate(z_densidade_hab_km2 = as.numeric(scale(log(densidade_hab_km2))),
                              z_pib_per_capita = as.numeric(scale(log(pib_per_capita))))
mod_log <- ajusta(dados_log)

sens <- bind_rows(irr_tab(mod, "1. Modelo final (n = 141)"),
                  irr_tab(mod_sem_vg, "2. Sem Várzea Grande (n = 140)"),
                  irr_tab(mod_sem_inf, sprintf("3. Sem os %d influentes (n = %d)",
                                               length(influentes), n - length(influentes))),
                  irr_tab(mod_log, "4. Densidade e PIB em log (n = 141)")) %>%
  mutate(variavel = rotulos[variavel])
nomes_mod <- unique(sens$modelo)
write.csv(sens, file.path(dir_out, "sensibilidade_IRR.csv"), row.names = FALSE)

comp_ajuste <- tibble(
  modelo = nomes_mod,
  AIC = c(AIC(mod), AIC(mod_sem_vg), AIC(mod_sem_inf), AIC(mod_log)),
  theta = c(mod$theta, mod_sem_vg$theta, mod_sem_inf$theta, mod_log$theta),
  max_cook = c(max(cooks.distance(mod)), max(cooks.distance(mod_sem_vg)),
               max(cooks.distance(mod_sem_inf)), max(cooks.distance(mod_log))),
  max_alavancagem = c(max(hatvalues(mod)), max(hatvalues(mod_sem_vg)),
                      max(hatvalues(mod_sem_inf)), max(hatvalues(mod_log))))
write.csv(comp_ajuste, file.path(dir_out, "sensibilidade_ajuste.csv"), row.names = FALSE)
print(comp_ajuste)

p_i3 <- sens %>%
  mutate(variavel = factor(variavel, levels = rev(rotulos)),
         modelo = factor(modelo, levels = rev(nomes_mod))) %>%
  ggplot(aes(IRR, variavel, color = modelo, group = modelo)) +
  geom_vline(xintercept = 1, linetype = 2, color = "grey45") +
  geom_errorbarh(aes(xmin = inf, xmax = sup), height = .25,
                 position = position_dodge(width = .7)) +
  geom_point(aes(shape = p < .05), size = 2.8, position = position_dodge(width = .7)) +
  scale_shape_manual(values = c(`FALSE` = 1, `TRUE` = 16),
                     labels = c("p ≥ 0,05", "p < 0,05"), name = NULL) +
  scale_color_manual(values = setNames(c(roxo_esc, "#E08A00", magenta, "#2A9D8F"), nomes_mod),
                     breaks = nomes_mod, name = NULL) +
  scale_x_log10() +
  labs(title = "Sensibilidade das razões de taxas às observações influentes",
       subtitle = "IRR por 1 DP de cada variável; IC 95%; eixo x em log", x = "IRR", y = NULL) +
  guides(color = guide_legend(ncol = 2)) + tema
salvar(p_i3, "I3_sensibilidade_IRR.png", w = 11, h = 7)

# =============================================================================
# 2. Padrão espacial
# =============================================================================
# Malha municipal: geodata-br (derivada da malha IBGE). Baixa se não existir.
arq_malha <- "Dados/mapa/geojs-51-mun.json"
if (!file.exists(arq_malha)) {
  dir.create(dirname(arq_malha), showWarnings = FALSE, recursive = TRUE)
  download.file("https://raw.githubusercontent.com/tbrugz/geodata-br/master/geojson/geojs-51-mun.json",
                arq_malha, mode = "wb")
}
mapa <- st_read(arq_malha, quiet = TRUE) %>%
  mutate(cod_mun = substr(id, 1, 6)) %>%
  select(cod_mun, nome = name) %>%
  st_make_valid()

geo <- mapa %>% inner_join(diag_inf, by = "cod_mun")
stopifnot(nrow(geo) == n)   # todos os 141 municípios casados

# --- Taxas: bruta, razão de incidência padronizada (SIR) e suavizada (Bayes empírico)
taxa_mt <- sum(geo$observado) / sum(geo$pop)
vizinhos <- poly2nb(geo, queen = TRUE)
pesos <- nb2listw(vizinhos, style = "W", zero.policy = TRUE)

eb_global <- EBest(geo$observado, geo$pop)
eb_local <- EBlocal(geo$observado, geo$pop, vizinhos)

geo <- geo %>% mutate(
  esperado_mt = pop * taxa_mt,
  sir = observado / esperado_mt,
  taxa_eb = 1e5 * eb_global$estmm,       # suavizada para a média do estado
  taxa_eb_local = 1e5 * eb_local$est,    # suavizada para a média dos vizinhos
  # parâmetros do Ministério da Saúde (taxa de detecção geral por 100 mil)
  classe_ms = cut(taxa_100mil, c(-Inf, 2, 10, 20, 40, Inf), right = FALSE,
                  labels = c("Baixo (< 2)", "Médio (2 a 9,99)", "Alto (10 a 19,99)",
                             "Muito alto (20 a 39,99)", "Hiperendêmico (≥ 40)")),
  classe_ms_eb = cut(taxa_eb, c(-Inf, 2, 10, 20, 40, Inf), right = FALSE,
                     labels = levels(classe_ms)))

cores_ms <- c("Baixo (< 2)" = "#F2F0F7", "Médio (2 a 9,99)" = "#CBC9E2",
              "Alto (10 a 19,99)" = "#9E9AC8", "Muito alto (20 a 39,99)" = "#756BB1",
              "Hiperendêmico (≥ 40)" = "#54278F")

cent <- suppressWarnings(st_point_on_surface(st_transform(geo, 5880))) %>% st_transform(4326)
rot_infl <- cent %>% filter(influente)

# --- M1: número de casos ------------------------------------------------------
p_m1 <- ggplot(geo) +
  geom_sf(fill = "grey96", color = "grey75", linewidth = .2) +
  geom_sf(data = filter(cent, observado > 0), aes(size = observado),
          shape = 21, fill = magenta, color = "white", alpha = .75) +
  geom_sf(data = filter(cent, observado == 0), shape = 4, size = 1.2, color = "grey50") +
  geom_text_repel(data = filter(cent, observado >= 50),
                  aes(label = municipio, geometry = geometry), stat = "sf_coordinates",
                  size = 3, color = roxo_esc, seed = 1) +
  scale_size_area(max_size = 16, breaks = c(5, 25, 50, 100, 250), name = "Casos") +
  labs(title = "Número de casos novos de hanseníase",
       subtitle = paste0("Mato Grosso, ", format(sum(geo$observado), big.mark = "."),
                         " casos; × = nenhum caso (", sum(geo$observado == 0), " municípios)")) + tema_mapa
salvar(p_m1, "M1_mapa_casos.png", w = 9, h = 8)

# --- M2: taxa bruta vs. suavizada (classes do Ministério da Saúde) ------------
mapa_classe <- function(var, titulo, sub) {
  ggplot(geo) + geom_sf(aes(fill = .data[[var]]), color = "white", linewidth = .15) +
    scale_fill_manual(values = cores_ms, drop = FALSE, name = NULL) +
    labs(title = titulo, subtitle = sub) + tema_mapa
}
p_m2 <- mapa_classe("classe_ms", "Taxa de detecção bruta",
                    "Casos por 100 mil hab. (classes do Ministério da Saúde)") +
  mapa_classe("classe_ms_eb", "Taxa suavizada (Bayes empírico)",
              "Encolhe as taxas instáveis de municípios pequenos") +
  plot_layout(guides = "collect") & theme(legend.position = "bottom")
salvar(p_m2, "M2_mapa_taxa_bruta_suavizada.png", w = 14, h = 7.5)

# --- M3: taxa contínua suavizada com rótulos dos influentes -------------------
p_m3 <- ggplot(geo) +
  geom_sf(aes(fill = taxa_eb), color = "white", linewidth = .15) +
  geom_sf(data = filter(geo, influente), fill = NA, color = magenta, linewidth = .7) +
  geom_text_repel(data = rot_infl, aes(label = municipio, geometry = geometry),
                  stat = "sf_coordinates", size = 3, color = "black",
                  bg.color = "white", min.segment.length = 0, seed = 2) +
  scale_fill_gradient(low = "#F2F0F7", high = "#3F007D", trans = "sqrt",
                      breaks = c(10, 40, 100, 200, 400), name = "por 100 mil\n(EB)") +
  labs(title = "Taxa suavizada e municípios influentes no modelo",
       subtitle = "Contorno magenta: Cook > 4/n") + tema_mapa
salvar(p_m3, "M3_mapa_taxa_eb_influentes.png", w = 9, h = 8)

# --- Autocorrelação espacial global -------------------------------------------
moran_eb <- EBImoran.mc(geo$observado, geo$pop, pesos, nsim = 9999, zero.policy = TRUE)
geo$res_pearson <- residuals(mod, type = "pearson")
moran_res <- moran.mc(geo$res_pearson, pesos, nsim = 9999, zero.policy = TRUE)
moran_tab <- tibble(
  medida = c("Taxa (Moran EB, Assunção-Reis)", "Resíduos de Pearson do modelo BN"),
  I = c(moran_eb$statistic, moran_res$statistic),
  p_valor_perm = c(moran_eb$p.value, moran_res$p.value))
write.csv(moran_tab, file.path(dir_out, "moran_global.csv"), row.names = FALSE)
print(moran_tab)

# --- M4: LISA (clusters locais) da taxa suavizada -----------------------------
lisa_cluster <- function(x, nome) {
  lm_ <- localmoran_perm(x, pesos, nsim = 9999, zero.policy = TRUE)
  xs <- as.numeric(scale(x)); lag_xs <- lag.listw(pesos, xs)
  pv <- lm_[, "Pr(z != E(Ii)) Sim"]
  factor(case_when(pv >= .05 ~ "Não significativo",
                   xs > 0 & lag_xs > 0 ~ "Alto-Alto",
                   xs < 0 & lag_xs < 0 ~ "Baixo-Baixo",
                   xs > 0 & lag_xs < 0 ~ "Alto-Baixo",
                   TRUE ~ "Baixo-Alto"),
         levels = c("Alto-Alto", "Baixo-Baixo", "Alto-Baixo", "Baixo-Alto", "Não significativo"))
}
geo$lisa_taxa <- lisa_cluster(log1p(geo$taxa_eb), "taxa")
geo$lisa_res <- lisa_cluster(geo$res_pearson, "res")
cores_lisa <- c("Alto-Alto" = "#B2182B", "Baixo-Baixo" = "#2166AC", "Alto-Baixo" = "#F4A582",
                "Baixo-Alto" = "#92C5DE", "Não significativo" = "grey92")

mapa_lisa <- function(var, titulo, sub) {
  lab <- cent %>% mutate(cl = geo[[var]]) %>% filter(cl %in% c("Alto-Alto", "Alto-Baixo"))
  ggplot(geo) + geom_sf(aes(fill = .data[[var]]), color = "white", linewidth = .15) +
    geom_text_repel(data = lab, aes(label = municipio, geometry = geometry),
                    stat = "sf_coordinates", size = 2.7, bg.color = "white",
                    min.segment.length = 0, seed = 3, max.overlaps = 30) +
    scale_fill_manual(values = cores_lisa, drop = FALSE, name = NULL) +
    labs(title = titulo, subtitle = sub) + tema_mapa
}
p_m4 <- mapa_lisa("lisa_taxa", "Clusters da taxa (LISA)",
                  paste0("log(taxa EB); Moran global I = ", virg(moran_eb$statistic, 2), " (p = ", virg(moran_eb$p.value, 4), ")")) +
  mapa_lisa("lisa_res", "Clusters dos resíduos do modelo",
            paste0("Resíduos de Pearson; Moran global I = ", virg(moran_res$statistic, 2), " (p = ", virg(moran_res$p.value, 4), ")")) +
  plot_layout(guides = "collect") & theme(legend.position = "bottom")
salvar(p_m4, "M4_lisa_taxa_residuos.png", w = 14, h = 7.5)

# --- M5: razão observado/esperado pelo modelo ---------------------------------
geo <- geo %>% mutate(oe_modelo = observado / esperado)
p_m5 <- ggplot(geo) +
  geom_sf(aes(fill = pmin(pmax(oe_modelo, 1/8), 8)), color = "white", linewidth = .15) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
                       trans = "log2", breaks = c(1/8, 1/4, 1/2, 1, 2, 4, 8),
                       labels = c("≤ 1/8", "1/4", "1/2", "1", "2", "4", "≥ 8"),
                       name = "Obs/Esp") +
  labs(title = "Casos observados ÷ esperados pelo modelo binomial negativo",
       subtitle = "Vermelho: mais casos do que as covariáveis explicam") + tema_mapa
salvar(p_m5, "M5_mapa_obs_esp_modelo.png", w = 9, h = 8)

# --- Tabelas finais -----------------------------------------------------------
tab_mun <- geo %>% st_drop_geometry() %>%
  transmute(cod_mun, municipio, pop, casos = observado, taxa_100mil = round(taxa_100mil, 1),
            taxa_eb = round(taxa_eb, 1), sir_mt = round(sir, 2), classe_ms,
            esperado_modelo = round(esperado, 1), oe_modelo = round(oe_modelo, 2),
            lisa_taxa, lisa_res, influente) %>%
  arrange(desc(taxa_eb))
write.csv(tab_mun, file.path(dir_out, "tabela_municipios_espacial.csv"), row.names = FALSE)

clusters <- tab_mun %>% filter(lisa_taxa == "Alto-Alto") %>%
  select(municipio, casos, taxa_100mil, taxa_eb, influente)
print(clusters)
cat("\nResultados em:", dir_out, "\n")

# =============================================================================
# 3. Grupos espaciais dos municípios influentes por resíduo
#    (vizinhança acumulada até 2ª ordem: vizinhos e vizinhos dos vizinhos)
# =============================================================================
nb_ate2 <- nblag_cumul(nblag(vizinhos, 2))
idx_res <- which(geo$influente & geo$motivo != "Alavancagem (covariável extrema)")
comp <- n.comp.nb(suppressWarnings(subset(nb_ate2, seq_len(n) %in% idx_res)))$comp.id
grupo_nome <- function(ms) case_when(
  any(ms == "castanheira") ~ "Noroeste",
  any(ms == "santa carmem") ~ "Norte (BR-163)",
  any(ms == "jaciara") ~ "Sudeste",
  TRUE ~ "Isolado")
grupos <- tibble(municipio = geo$municipio[idx_res], comp = comp) %>%
  group_by(comp) %>% mutate(grupo = grupo_nome(municipio)) %>% ungroup()
geo <- geo %>% left_join(select(grupos, municipio, grupo), by = "municipio") %>%
  mutate(grupo = case_when(!is.na(grupo) ~ grupo,
                           influente ~ "Influente por alavancagem",
                           TRUE ~ "Não influente"),
         grupo = factor(grupo, levels = c("Noroeste", "Norte (BR-163)", "Sudeste",
                                          "Influente por alavancagem", "Não influente")))
write.csv(st_drop_geometry(geo) %>% filter(influente) %>%
            select(municipio, grupo, observado, esperado, taxa_100mil, cook, dffits),
          file.path(dir_out, "grupos_espaciais_influentes.csv"), row.names = FALSE)

cent_g <- suppressWarnings(st_point_on_surface(st_transform(geo, 5880))) %>% st_transform(4326)
p_m6 <- ggplot(geo) +
  geom_sf(aes(fill = grupo), color = "white", linewidth = .15) +
  geom_text_repel(data = filter(cent_g, influente), aes(label = municipio, geometry = geometry),
                  stat = "sf_coordinates", size = 3, bg.color = "white",
                  min.segment.length = 0, seed = 4) +
  scale_fill_manual(values = c("Noroeste" = "#B2182B", "Norte (BR-163)" = "#2166AC",
                               "Sudeste" = "#E08A00", "Influente por alavancagem" = roxo,
                               "Não influente" = "grey92"), name = NULL) +
  labs(title = "Grupos espaciais dos municípios influentes",
       subtitle = "Influentes por resíduo agrupados por vizinhança de até 2ª ordem") + tema_mapa
salvar(p_m6, "M6_grupos_espaciais_influentes.png", w = 9, h = 8)
print(grupos)
