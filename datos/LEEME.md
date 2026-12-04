# Datos

Los datos de black carbon de la Estación Portillo están cubiertos por un
**acuerdo de confidencialidad**: no están en este repositorio y no deben
subirse. La carpeta `datos/crudos/` está excluida en `.gitignore`.

## Cómo obtenerlos

Se solicitan al grupo que opera la Estación Portillo (grupo Cereceda), que
entregó los archivos usados en este proyecto.

## Dónde ponerlos

Copiar los seis archivos originales, con estos nombres exactos, en
`datos/crudos/`:

| Instrumento | Archivo |
|---|---|
| MAAP 2022 | `BC_Portillo_2022(csv).csv` |
| MAAP 2023 | `BC_portillo_2023(csv).csv` |
| MAAP 2024 | `BC_Portillo_2024(csv).csv` |
| Magee AE33 2022 | `Datos_Magee_2022_suavizados.csv` |
| Magee AE33 2023 | `Magee2023_suavizados.csv` |
| Magee AE33 2024 | `Magee2024_suavizados.csv` |

## Sin los datos

`R/05_datos_sinteticos.R` genera datos simulados con la misma estructura
(`resultados/sinteticos/dat_bc.rds`), y con ellos corren todos los modelos.
Los números cambian, pero el código y las figuras son los mismos.
