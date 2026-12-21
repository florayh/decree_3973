#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# Replication package: Decree 3973 and fire in Bolivia
# Purpose: Display names for protected areas and Indigenous territories. Sourced by
#          scripts 14 and 15.
#
# Run from the root of the replication package.
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

short_names <- c(
  "CENTRAL DE ORG DE LOS PUEBLOS NATIVOS GUARAYOS (COPNAG)" = "Guarayos (COPNAG)",
  "PUEBLO INDIGENA CHIQUITANO DE MONTE VERDE" = "Monte Verde",
  "CENTRAL INDIGENA REIVINDICATIVA DE LA PROV ANGEL SANDOVAL CIRPAS" = "Pantanal (CIRPAS)",
  "SUBCENTRAL DEL PUEBLO INDIGENA ITONAMA" = "Itonama",
  "CAPITANIA DEL ALTO Y BAJO ISOSO CABI" = "Isoso (CABI)",
  "SUB-CENTRAL DEL TERRITORIO INDIGENA PARQUE NACIONAL ISIBORO-SECURE TIPNIS" = "TIPNIS",
  "GRAN CONCEJO TSIMANE CHIMANE" = "Tsimane",
  "CAPITANIA INDIGENA CHACOBO - PACAHUARA" = "Chacobo-Pacahuara",
  "ORGANIZACION INDIGENA DE CAVINENOS DE LA AMAZONIA" = "Cavineños",
  "ORGANIZACION TERRITORIAL INDIGENA TACANA-CAVINENO" = "Tacana-Cavineño",
  "TERRITORIO INDIGENA MULTIETNICO (TIM)" = "TIM",
  "PUEBLO INDIGENA CHIQUITANO DE LOMERIO" = "Lomerío",
  "ASOCIACION COMUNITARIA CICOL" = "Lomerío (CICOL)",
  "ASOC COM SUB CENTRAL INDIGENA CAYUBABA" = "Cayubaba",
  "CENTRAL INDIGENA DEL BAJO PARAGUA CIBAPA" = "Bajo Paraguá (CIBAPA)",
  "CONCEJO REGIONAL T''SMANE MOSETENES-PILON LAJAS" = "Pilón Lajas (Tsimane-Mosetene)",
  "SUB CENTRAL DEL TERRITORIO INDIGENA MOJENO IGNACIANO" = "Mojeño Ignaciano",
  "CONSEJO INDIGENA DE LOS PUEBLOS TACANAS (CIPTA)" = "Tacana (CIPTA)",
  # Protected areas: accents
  "ITENEZ" = "Iténez",
  "RIOS BLANCO Y NEGRO" = "Ríos Blanco y Negro",
  "ISIBORO SECURE" = "Isiboro Sécure (TIPNIS)",
  "PAMPAS DEL RIO YACUMA" = "Pampas del Río Yacuma",
  "SAN MATIAS" = "San Matías",
  "OTUQUIS" = "Otuquis",
  "KENNETH LEE" = "Kenneth Lee",
  "HUMEDALES DEL NORTE" = "Humedales del Norte",
  "NOEL KEMPFF MERCADO" = "Noel Kempff Mercado",
  "KAA-IYA DEL GRAN CHACO" = "Kaa-Iya del Gran Chaco",
  "AMBORO" = "Amboró",
  "PILON LAJAS" = "Pilón Lajas",
  "RESERVA DE COBAIPO" = "Copaibo",
  "BAJO PARAGUA" = "Bajo Paraguá",
  "NEMBI GUASU" = "Ñembi Guasu",
  "ÑEMBI GUASU" = "Ñembi Guasu"
)

NAME_MAX_CHARS <- 34

#' Display name for a zone.
#' @param x character, zone_name as stored in zones_*_lookup.csv
#' @param max_chars integer, truncation length for the title-case fallback
#' @return character; short label from `short_names` or a title-cased fallback.
#'   Fallbacks and truncations are reported with message() so they can be
#'   added to `short_names`.
display_name <- function(x, max_chars = NAME_MAX_CHARS) {
  x <- gsub("[~^`]", "", x)
  out <- short_names[x]
  miss <- is.na(out)
  tc <- tools::toTitleCase(tolower(x[miss]))
  tc <- gsub("\\b(De|Del|La|Las|Los|Y|El|En)\\b", "\\L\\1", tc, perl = TRUE)
  trunc <- nchar(tc) > max_chars
  tc <- ifelse(trunc, paste0(substr(tc, 1, max_chars - 3), "..."), tc)
  out[miss] <- tc
  if (any(miss)) message("display_name: fallback used for: ", paste(unique(x[miss]), collapse = "; "))
  if (any(trunc)) message("display_name: truncated: ", paste(unique(x[miss][trunc]), collapse = "; "))
  unname(out)
}

#' Short PA category + jurisdiction label, e.g. "PN (nac.)".
#' @param cat character, `cat` field of pa_cleaned.shp
#' @param jur character, `jur_ap` field (NACIONAL / DEPARTAMENTAL / MUNICIPAL / REGIONAL)
pa_cat_short <- function(cat, jur) {
  s <- data.table::fifelse(grepl("PARQUE NACIONAL", cat), "PN",
       data.table::fifelse(grepl("MANEJO INTEGRADO", cat), "ANMI",
       data.table::fifelse(grepl("RESERVA", cat), "Reserva",
       data.table::fifelse(grepl("REFUGIO|SANTUARIO", cat), "Refugio",
       data.table::fifelse(grepl("PATRIMONIO", cat), "Patrimonio",
       data.table::fifelse(grepl("PARQUE", cat), "Parque", "Otra"))))))
  j <- data.table::fifelse(jur == "NACIONAL", "nac.", data.table::fifelse(jur == "DEPARTAMENTAL", "dep.",
       data.table::fifelse(jur == "MUNICIPAL", "mun.", "reg.")))
  paste0(s, " (", j, ")")
}

# Escape for LaTeX (apply after display_name)
tex_escape <- function(x) {
  x <- gsub("\\\\", "\\\\textbackslash{}", x)
  gsub("([&%$#_{}])", "\\\\\\1", x)
}
