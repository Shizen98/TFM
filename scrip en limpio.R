############################################################################
#                              SCRIP TFM:                                  #
#                                                                          #
#         Seguimiento con GPS y análisis del uso del espacio               #
#  de los caballos ferales (Equus caballus) en el ENP de Sierra Nevada     #
############################################################################

# Máster: Conservación, gestión y restauración de la biodiversidad
# UGR Promoción 2024/2025
# AUTORA: JULIA TORRES ANAYA
# Fecha última modificación: 31/12/2025
# LENGUAJE: R

#############################################################################
#                                LIBRERIAS                                  #
#############################################################################
library(terra)
library(dplyr)
library(sp)
library(raster)
library(readxl)
library(lubridate)
library(ggplot2)
library(sf)
library(leaflet)
library(move)
library(adehabitatHR)
library(adehabitatLT)
library(geosphere)
library(viridis)
library(RColorBrewer)
library(purrr)
library(lme4)
library(stringr)


##############################################################################
#             LIMPIEZA, FILTRADO Y ESTRUCTURACIÓN DE LOS DATOS               #
##############################################################################

coordenadas_caballos_completas <- read.csv("~/R/TFM/datos completos tfm/data_collars.csv", stringsAsFactors = FALSE)
coordenadas_caballos <- coordenadas_caballos_completas [,c("lat", "lng", "time_stamp", "id_collar")]


coordenadas_caballos$time_stamp <- as.POSIXct(coordenadas_caballos$time_stamp, format = "%Y-%m-%d %H:%M:%S")


asignaciones <- data.frame(
  caballo = c("Ulex", "Ulex", 
              "Thymus", "Thymus", 
              "Neboa", "Neboa", 
              "Vulpia", "Vulpia"),
  id_collar = c("CI125", "CI127", 
                "CI124", "CI125", 
                "CI126", "CI124", 
                "CI126", "CI127"),
  inicio = as.POSIXct(c("2023-04-20 12:00:00", "2023-11-24 12:00:00", 
                        "2023-09-05 12:00:00", "2024-04-01 12:00:00", 
                        "2023-05-29 12:00:00", "2024-04-29 12:00:00", 
                        "2024-12-15 12:00:00", "2025-03-28 12:00:00")),
  fin = as.POSIXct(c("2023-11-24 10:00:00", "2024-03-20 10:00:00", 
                     "2024-04-01 10:00:00", "2100-01-01 10:00:00", 
                     "2024-04-29 10:00:00", "2100-01-01 10:00:00", 
                     "2025-03-28 10:00:00", "2100-01-01 10:00:00")),
  stringsAsFactors = FALSE
)


coordenadas_caballos$caballo <- NA

for (i in 1:nrow(asignaciones)) {
  mask <- coordenadas_caballos$id_collar == asignaciones$id_collar[i] &
    coordenadas_caballos$time_stamp >= asignaciones$inicio[i] &
    coordenadas_caballos$time_stamp <  asignaciones$fin[i]
  coordenadas_caballos$caballo[mask] <- asignaciones$caballo[i]
}


df1 <- coordenadas_caballos[!is.na(coordenadas_caballos$caballo),]

duplicados <- df1 %>%
  group_by(caballo, time_stamp) %>%
  filter(n() > 1)

nrow(duplicados)  
df <- df1 %>%
  distinct(caballo, time_stamp, .keep_all = TRUE)


duplicados <- df %>%
  group_by(caballo, time_stamp) %>%
  filter(n() > 1)
nrow(duplicados)


ggplot(df, aes(x = lng, y = lat, color = caballo)) +
  geom_point(alpha = 0.6, size = 2) +
  theme_minimal() +
  labs(title = "Ubicación por caballo", x = "Longitud", y = "Latitud", color="Caballo")


datos <- df
coordinates(datos) <- ~lng + lat
proj4string(datos) <- CRS("+proj=longlat +datum=WGS84")


datos_utm <- spTransform(datos, CRS("+init=epsg:32630"))


datos_utm_sf <- st_as_sf(datos_utm)

st_write(
  datos_utm_sf,
  "C:/Users/julia/OneDrive/Documentos/R/TFM/puntos_caballos_utm30.gpkg",
  layer = "caballos_gps",
  delete_layer = TRUE
)

###############################################################################
#                          ANÁLISIS DEL AREA DE CAMPEO                       #
##############################################################################

################     MCP: poligono minimo convexo  #####################

# MCP por animal
mcp_area_caballo <- mcp(datos[, "caballo"], percent = 100)
mcp_area_caballo@data$caballo <- rownames(mcp_area_caballo@data)
mcp_sf <- st_as_sf(mcp_area_caballo)
colores <- c("Thymus" = "red", "Ulex" = "blue", "Vulpia" = "green", "Neboa" = "orange")
datos_sf <- st_as_sf(datos, coords = c("lng", "lat"), crs = 4326)
datos_sf$color <- colores[datos_sf$caballo]
leaflet() %>%
  addTiles() %>%
  addProviderTiles(providers$Esri.WorldImagery) %>%
  addPolygons(
    data = mcp_sf,
    fillColor = ~colores[caballo],
    color = ~colores[caballo],
    weight = 2,
    fillOpacity = 0.4,
    label = ~caballo
  ) %>%
  addCircleMarkers(
    data = datos_sf,
    radius = 2,
    color = ~color,
    stroke = FALSE,
    fillOpacity = 0.8,
    label = ~caballo
  ) %>%
  addScaleBar(position = "bottomleft")
for (caballo in names(colores)) {
  poligono <- mcp_sf[mcp_sf$caballo == caballo, ]
  poligono_utm <- st_transform(poligono, crs = 32630)
  st_write(
    poligono_utm,
    paste0("C:/Users/julia/OneDrive/Documentos/R/TFM/mcp_", caballo, ".gpkg"),
    layer = paste0("mcp_", caballo),
    delete_layer = TRUE
  )
}


#conjunto 
datos_todos <- datos
datos_todos@data$grupo <- "todos"
mcp_todos <- mcp(datos_todos["grupo"], percent = 100)
print(mcp_todos)
leaflet() %>%
  addTiles() %>%
  addProviderTiles(providers$Esri.WorldImagery) %>%  
  addScaleBar(position = "bottomleft") %>%
  addPolygons(data = st_as_sf(mcp_todos), color = "purple", weight = 2, fillOpacity = 0.3) %>%
  addCircleMarkers(data = as.data.frame(datos), lng = ~lng, lat = ~lat, radius = 1, color = "black")
mcp_todos_sf <- st_as_sf(mcp_todos)            
mcp_todos_utm <- st_transform(mcp_todos_sf, 32630)  
st_write(
  mcp_todos_utm,
  "C:/Users/julia/OneDrive/Documentos/R/TFM/mcp_todos.gpkg",
  layer = "mcp_todos",
  delete_layer = TRUE
)



####################        KERNEL        ##################


#Kernel 95
utm <- spTransform(datos, CRS("+proj=utm +zone=19 +south +datum=WGS84"))
kernel <- kernelUD(utm[, "caballo"], h = "href")
kernel_area_95 <- getverticeshr(kernel, percent = 95)
leaflet() %>%
  addProviderTiles(providers$Esri.WorldImagery) %>%  
  addScaleBar(position = "bottomleft") %>%
  addPolygons(data = st_as_sf(spTransform(kernel_area_95, CRS("+proj=longlat +datum=WGS84"))),
              color = "blue", weight = 2, fillOpacity = 0.3)
kernel_95_sf <- st_as_sf(kernel_area_95)                      
kernel_95_utm <- st_transform(kernel_95_sf, 32630)           

st_write(
  kernel_95_utm,
  "C:/Users/julia/OneDrive/Documentos/R/TFM/kernel_95.gpkg",
  layer = "kernel_95",
  delete_layer = TRUE
)


#kernel 50
utm <- spTransform(datos, CRS("+proj=utm +zone=19 +south +datum=WGS84"))
kernel <- kernelUD(utm[, "caballo"], h = "href")
kernel_area_50 <- getverticeshr(kernel, percent = 50)
leaflet() %>%
  addProviderTiles(providers$Esri.WorldImagery) %>%  
  addScaleBar(position = "bottomleft") %>%
  addPolygons(data = st_as_sf(spTransform(kernel_area_50, CRS("+proj=longlat +datum=WGS84"))),
              color = "blue", weight = 2, fillOpacity = 0.3)

kernel_50_sf <- st_as_sf(kernel_area_50)                       
kernel_50_utm <- st_transform(kernel_50_sf, 32630)            

st_write(
  kernel_50_utm,
  "C:/Users/julia/OneDrive/Documentos/R/TFM/kernel_50.gpkg",
  layer = "kernel_50",
  delete_layer = TRUE
)



####################  PUENTES BROWNIANIOS  ########################

df$time_stamp <- as.POSIXct(df$time_stamp, format="%Y-%m-%d %H:%M:%S", tz="UTC")

df_prepared <- df %>%
  arrange(caballo, time_stamp) %>%
  as.data.frame()

data_move <- move(
  x = df_prepared$lng,
  y = df_prepared$lat,
  time = df_prepared$time_stamp,
  data = df_prepared,
  proj = CRS("+proj=longlat +datum=WGS84"),
  animal = df_prepared$caballo
)

data_move_utm <- spTransform(data_move, CRS("+init=epsg:32630"))
ext_global <- extent(data_move_utm) * 2.0  
base_raster <- raster(ext_global, res = 30, crs = projection(data_move_utm))
move_list <- split(data_move_utm)
res_areas <- data.frame(Caballo = character(), Area_Ha = numeric())

for(i in seq_along(move_list)){
  caballo_actual <- names(move_list)[i]

  if(n.locs(move_list[[i]]) < 31){
    next
  }
  
  resultado <- try({
    brownian.bridge.dyn(
      object = move_list[[i]],
      raster = base_raster,
      location.error = 15,   #error del GPS
      window.size = 31,
      margin = 11,
      time.step = 60         
    )
  })
  
  if(class(resultado) != "try-error"){
    ud_vol <- getVolumeUD(resultado)
    writeRaster(
      ud_vol,
      filename = file.path("Resultados_BBMM", paste0("dBBMMp_", caballo_actual, ".tif")),
      format = "GTiff",
      overwrite = TRUE
    )}
  
  rm(resultado); gc()
}


# en 1 caballo da error por gap temporal. Vulpia: 
df_vulpia <- df_prepared %>% 
  filter(caballo == "Vulpia") 
    
    
df_vulpia <- df_vulpia %>%
  arrange(time_stamp) %>%
  mutate(
    time_stamp = as.POSIXct(time_stamp, format="%Y-%m-%d %H:%M:%S", tz="UTC"),
    dt = c(NA, diff(time_stamp))
  )
  

gap_threshold <- 24*3600  
gap_row <- which(df_vulpia$dt > gap_threshold)
start_idx <- c(1, gap_row + 1)           
end_idx <- c(gap_row, nrow(df_vulpia))  
segments <- mapply(function(s,e) df_vulpia[s:e, ], start_idx, end_idx, SIMPLIFY = FALSE)



for(i in seq_along(segments)){
  seg <- segments[[i]]
  if(nrow(seg) < 31){
    next
  }
  
  mv <- move(
    x = seg$lng, y = seg$lat, time = seg$time_stamp,
    data = seg, proj = CRS("+proj=longlat +datum=WGS84"), 
    animal = paste0("Vulpia_seg", i)
  )

  mv_utm <- spTransform(mv, CRSobj = CRS("+init=epsg:32630"))
  
  ext_global <- extent(mv_utm) * 2.0
  base_raster <- raster(ext_global, res = 30, crs = projection(mv_utm))
  
  resultado <- brownian.bridge.dyn(
    object = mv_utm, raster = base_raster,
    location.error = 15, window.size = 31,
    margin = 11, time.step = 60
  )
  
  ud_vol <- getVolumeUD(resultado)
  out_file <- file.path("Resultados_BBMM", paste0("dBBMMp_Vulpia_seg", i, ".tif"))
  writeRaster(ud_vol, filename = out_file, format="GTiff", overwrite=TRUE)
  rm(resultado); gc()
}




##############################################################################
#######        PATRONES DE MOVIMIENTO (elimnado del tfm)              ########
##############################################################################
df_gps <-df_prepared
df_gps$time_stamp <- as.POSIXct(df_gps$time_stamp, tz = "UTC")

df_gps <- df_gps %>%
  arrange(caballo, time_stamp) %>%
  group_by(caballo) %>%
  mutate(
    lng_prev = lag(lng),
    lat_prev = lag(lat),
    distancia_m = distVincentyEllipsoid(
      cbind(lng_prev, lat_prev),
      cbind(lng, lat)
    )
  ) %>%
  filter(!is.na(distancia_m)) %>%
  ungroup()

df_gps <- df_gps %>%
  group_by(caballo) %>%
  mutate(
    p57_5 = quantile(distancia_m, 0.575, na.rm = TRUE),
    p97_5 = quantile(distancia_m, 0.975, na.rm = TRUE),
    comportamiento = case_when(
      distancia_m <= p57_5 ~ "Descanso",
      distancia_m <= p97_5 ~ "Alimentación",
      TRUE ~ "Movimiento"
    ),
    mes = month(time_stamp, label = TRUE, abbr = TRUE),
    hora = hour(time_stamp)
  ) %>%
  ungroup()

mensual_caballo <- df_gps %>%
  group_by(caballo, mes, comportamiento) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(caballo, mes) %>%
  mutate(pct = n / sum(n) * 100) %>%
  ungroup()


mensual_stats <- mensual_caballo %>%
  group_by(mes, comportamiento) %>%
  summarise(
    pct_media = mean(pct),
    pct_sd = sd(pct),
    .groups = "drop"
  )


horario_caballo <- df_gps %>%
  group_by(caballo, hora, comportamiento) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(caballo, hora) %>%
  mutate(pct = n / sum(n) * 100) %>%
  ungroup()


horario_stats <- horario_caballo %>%
  group_by(hora, comportamiento) %>%
  summarise(
    pct_media = mean(pct),
    pct_sd = sd(pct),
    .groups = "drop"
  )


write.csv(mensual_stats, "Comportamiento_Mensual_Estadisticas.csv", row.names = FALSE)
write.csv(horario_stats, "Comportamiento_Horario_Estadisticas.csv", row.names = FALSE)


p_mes <- ggplot(mensual_stats,
                aes(x = mes, y = pct_media,
                    color = comportamiento, group = comportamiento)) +
  geom_line(linewidth = 1.2) +
  geom_ribbon(
    aes(ymin = pct_media - pct_sd,
        ymax = pct_media + pct_sd,
        fill = comportamiento),
    alpha = 0.25,
    color = NA
  ) +
  scale_color_viridis_d(option = "turbo") +
  scale_fill_viridis_d(option = "turbo") +
  labs(
    title = "Variación mensual del comportamiento",
    x = "Mes",
    y = "% del tiempo"
  ) +
  theme_minimal(base_size = 14) +
  theme(panel.background = element_rect(fill = "white"))

ggsave("Comportamiento_Mensual.png", p_mes, width = 10, height = 6, dpi = 300)


p_hora <- ggplot(horario_stats,
                 aes(x = hora, y = pct_media,
                     color = comportamiento, group = comportamiento)) +
  geom_line(linewidth = 1.2) +
  geom_ribbon(
    aes(ymin = pct_media - pct_sd,
        ymax = pct_media + pct_sd,
        fill = comportamiento),
    alpha = 0.25,
    color = NA
  ) +
  scale_color_viridis_d(option = "turbo") +
  scale_fill_viridis_d(option = "turbo") +
  labs(
    title = "Patrón diario del comportamiento",
    x = "Hora del día",
    y = "% del tiempo"
  ) +
  theme_minimal(base_size = 14) +
  theme(panel.background = element_rect(fill = "white"))

ggsave("Comportamiento_Diario.png", p_hora, width = 10, height = 6, dpi = 300)



###############################################################################
###                           USO DEL ESPACIO                               ##
##############################################################################

veg <- st_read(
  "/vsizip/C:/Users/julia/OneDrive/Documentos/R/TFM/ecosystems_sn.zip/ecosystems_sn.shp",
  quiet = TRUE)
veg <- st_transform(veg, 32630)
veg <- st_make_valid(veg)

gps_sf <- st_as_sf(df_gps, coords = c("lng","lat"), crs = 4326)
gps_sf <- st_transform(gps_sf, 32630)

gps_veg <- st_join(gps_sf, veg, join = st_intersects) %>%
  filter(!is.na(ecosistema)) %>%
  mutate(
    mes = month(time_stamp),
    mes_label = month(time_stamp, label = TRUE, abbr = TRUE),
    caballo = factor(caballo),
    ecosistema = factor(ecosistema)
  )

monthly_usage <- gps_veg %>%
  group_by(caballo, mes, ecosistema) %>%
  summarise(n_points = n(), .groups = "drop") %>%
  group_by(caballo, mes) %>%
  mutate(pct = n_points / sum(n_points) * 100) %>%
  ungroup()

monthly_summary <- monthly_usage %>%
  group_by(mes, ecosistema) %>%
  summarise(
    pct_mean = mean(pct),
    pct_sd = sd(pct),
    .groups = "drop"
  ) %>%
  mutate(mes_label = month(mes, label = TRUE, abbr = TRUE))


n_ecos <- length(unique(monthly_summary$ecosistema)) 

p <- ggplot(monthly_summary, aes(x = mes_label, y = pct_mean, color = ecosistema, group = ecosistema)) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 2) +
  geom_ribbon(aes(ymin = pct_mean - pct_sd, ymax = pct_mean + pct_sd, fill = ecosistema), alpha = 0.2, color = NA) +
  scale_color_manual(values = brewer.pal(n = n_ecos, name = "Set3")) +
  scale_fill_manual(values = brewer.pal(n = n_ecos, name = "Set3")) +
  labs(
    x = "Mes",
    y = "% uso del ecosistema",
    title = "Uso mensual de los ecosistemas por los caballos ferales",
    color = "Ecosistema",
    fill = "Ecosistema"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA)
  )


print(p)
ggsave(
  "uso_ecosistemas_mensual.png", 
  plot = p, 
  width = 10, height = 6, dpi = 300,
  bg = "white"  
)



########################################################
## MODELO DE SELECCIÓN DE HÁBITAT (RSF)   ###
########################################################


df_gps <- df %>%
  as.data.frame() %>%
  mutate(fecha = as.Date(time_stamp))

gps_sf <- st_as_sf(
  df_gps,
  coords = c("lng", "lat"),
  crs = 4326
)
gps_sf <- st_transform(gps_sf, 32630)



veg <- st_read(
  "/vsizip/C:/Users/julia/OneDrive/Documentos/R/TFM/ecosystems_sn.zip/ecosystems_sn.shp",
  quiet = TRUE
)
veg <- st_transform(veg, 32630)



gps_used <- st_join(gps_sf, veg, join = st_intersects) %>%
  mutate(used = 1) %>%
  select(caballo, ecosistema, used, geometry)



gps_sp <- as(gps_sf, "Spatial")

mcp_ind <- mcp(gps_sp[,"caballo"], percent = 95)

set.seed(123)
available_pts <- map_dfr(unique(gps_sf$caballo), function(cab){
  
  mcp_poly <- mcp_ind[mcp_ind@data$id == cab, ]
  mcp_sf <- st_as_sf(mcp_poly)
  
  n_used <- sum(gps_sf$caballo == cab)
  n_avail <- n_used * 5
  
  pts <- st_sample(mcp_sf, size = n_avail, type = "random")
  
  st_sf(
    caballo = cab,
    geometry = pts,
    used = 0
  )
})


available_pts <- st_join(available_pts, veg, join = st_intersects) %>%
  filter(!is.na(ecosistema)) %>%
  select(caballo, ecosistema, used, geometry)

rsf_data <- bind_rows(gps_used, available_pts) %>%
  st_drop_geometry() %>%
  filter(!ecosistema %in% c("Encinares", "Pinares autóctonos de P. sylvestris")) %>%
  mutate(
    ecosistema = factor(ecosistema),
    caballo = factor(caballo)
  ) %>%
  group_by(ecosistema, caballo) %>%
  filter(sum(used == 1) > 0, sum(used == 0) > 0) %>%
  ungroup() %>%
  droplevels()


ref_ecosistema <- "Matorral de alta montaña (enebrales, sabinales, piornales)"
if(ref_ecosistema %in% levels(rsf_data$ecosistema)){
  rsf_data$ecosistema <- relevel(rsf_data$ecosistema, ref = ref_ecosistema)
}




rsf_mixed <- glmer(
  used ~ ecosistema + (1 | caballo),
  data = rsf_data,
  family = binomial,
  control = glmerControl(optimizer = "bobyqa")
)

summary(rsf_mixed)



coef_tab <- summary(rsf_mixed)$coefficients

rsf_results <- data.frame(
  ecosistema = rownames(coef_tab),
  beta = coef_tab[, "Estimate"],
  SE = coef_tab[, "Std. Error"],
  z = coef_tab[, "z value"],
  p = coef_tab[, "Pr(>|z|)"],
  RS = exp(coef_tab[, "Estimate"])
)


if(!ref_ecosistema %in% rsf_results$ecosistema){
  rsf_results <- bind_rows(rsf_results, data.frame(
    ecosistema = ref_ecosistema,
    beta = 0,
    SE = 0,
    z = NA,
    p = NA,
    RS = 1
  ))
}


rsf_results <- rsf_results %>%
  filter(ecosistema != "(Intercept)") %>%
  mutate(ecosistema_clean = str_remove(ecosistema, "^ecosistema") %>% str_trim())


max_RS <- min(max(rsf_results$RS, na.rm = TRUE), 5)

rsf_results <- rsf_results %>%
  mutate(
    RS_plot = pmin(RS, max_RS),
    lower = pmin(exp(beta - 1.96*SE), max_RS),
    upper = pmin(exp(beta + 1.96*SE), max_RS)
  )


ggplot(rsf_results, aes(x = ecosistema_clean, y = RS_plot, fill = ecosistema_clean)) +
  geom_col(width = 0.8) +
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.2, color = "black") +
  geom_hline(yintercept = 1, linetype = "dashed", color = "red") +
  labs(
    x = "Ecosistema",
    y = "Razón de selección (RS)",
    title = "Selección de hábitat por ecosistema (RSF mixto)"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)
  ) +
  scale_y_continuous(
    limits = c(0, max_RS),
    breaks = seq(0, max_RS, by = 1)
  )


rsf_results_table <- rsf_results %>%
  filter(ecosistema != "(Intercept)") %>%
  mutate(
    RS_plot = pmin(RS, max_RS),
    lower_plot = pmin(lower, max_RS),
    upper_plot = pmin(upper, max_RS)
  ) %>%
  select(ecosistema_clean, RS_plot, lower_plot, upper_plot)

write.csv(rsf_results_table, "Resultados_RSF_modelo_coherente.csv", row.names = FALSE)

png("RSF_grafico.png", width = 1800, height = 2000, res = 200)  # tamaño y resolución
ggplot(rsf_results, aes(x = ecosistema_clean, y = RS_plot, fill = ecosistema_clean)) +
  geom_col(width = 0.8) +
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.2, color = "black") +
  geom_hline(yintercept = 1, linetype = "dashed", color = "red") +
  labs(
    x = "Ecosistema",
    y = "Razón de selección (RS)",
    title = "Selección de hábitat por ecosistema (RSF mixto)"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)
  ) +
  scale_y_continuous(
    limits = c(0, max_RS),
    breaks = seq(0, max_RS, by = 1)
  )
dev.off()





