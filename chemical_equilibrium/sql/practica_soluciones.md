# Soluciones de la práctica de SQL

Respuestas de [practica.md](practica.md). Las tablas de resultado son la salida real de
`sql/correr_consulta.py` sobre la base llena con
`ejercicios/Ej. Sesion 29/s29_ej2_reformado_co2_gibbs.py`.

Casi todas las preguntas tienen más de una consulta correcta. La tuya está bien si da las
mismas filas.

## 1. Corridas a 100 bar

```sql
SELECT caso, n_total_gas
FROM corridas
WHERE ejercicio = 's29_ej2_reformado_co2_gibbs'
  AND P_bar = 100
  AND variante = 'phi_pitzer';
```

```
caso           n_total_gas
-------------  -----------
CO2=0.5 P=100     3.328827
CO2=1 P=100       3.877785
CO2=2 P=100       4.989740
(3 filas)
```

Las tres condiciones van unidas con `AND`: una fila sale solo si cumple todas.

## 2. La corrida con más gas

```sql
SELECT caso, variante, n_total_gas
FROM corridas
WHERE ejercicio = 's29_ej2_reformado_co2_gibbs'
ORDER BY n_total_gas DESC
LIMIT 1;
```

```
caso       variante  n_total_gas
---------  --------  -----------
CO2=2 P=1  phi_1        6.465709
(1 fila)
```

`ORDER BY ... DESC` pone primero el valor más grande y `LIMIT 1` se queda con esa fila.

## 3. Fracción mol de H2

```sql
SELECT c.caso, r.y AS y_H2
FROM corridas AS c
JOIN resultados AS r ON r.corrida_id = c.corrida_id
WHERE c.ejercicio = 's29_ej2_reformado_co2_gibbs'
  AND c.variante = 'phi_1'
  AND r.especie = 'H2'
ORDER BY r.y DESC;
```

```
caso               y_H2
-------------  --------
CO2=0.5 P=1    0.514043
CO2=1 P=1      0.435772
CO2=2 P=1      0.321804
CO2=0.5 P=100  0.144050
CO2=1 P=100    0.118223
CO2=2 P=100    0.091858
(6 filas)
```

El caso y la variante están en `corridas` y la fracción mol en `resultados`; el `JOIN` las une
por `corrida_id`.

## 4. Conversión mínima, máxima y promedio por presión

```sql
SELECT c.P_bar,
       COUNT(*)     AS corridas,
       MIN(i.valor) AS X_CH4_min,
       MAX(i.valor) AS X_CH4_max,
       AVG(i.valor) AS X_CH4_promedio
FROM corridas AS c
JOIN indicadores AS i ON i.corrida_id = c.corrida_id AND i.nombre = 'X_CH4'
WHERE c.ejercicio = 's29_ej2_reformado_co2_gibbs'
  AND c.variante = 'phi_pitzer'
GROUP BY c.P_bar
ORDER BY c.P_bar;
```

```
P_bar  corridas  X_CH4_min  X_CH4_max  X_CH4_promedio
-----  --------  ---------  ---------  --------------
    1         3   0.915317   0.982847        0.951017
  100         3   0.164414   0.244870        0.199392
(2 filas)
```

`GROUP BY c.P_bar` hace un grupo por presión y cada función de agregado da un número por
grupo.

## 5. Especies que se forman pero no se alimentan

```sql
SELECT r.especie, r.n
FROM corridas AS c
JOIN resultados AS r ON r.corrida_id = c.corrida_id
LEFT JOIN alimentacion AS a ON a.corrida_id = r.corrida_id AND a.especie = r.especie
WHERE c.ejercicio = 's29_ej2_reformado_co2_gibbs'
  AND c.caso = 'CO2=1 P=1'
  AND c.variante = 'phi_1'
  AND a.especie IS NULL
ORDER BY r.especie;
```

```
especie         n
-------  --------
CO       1.462188
H2       2.357444
(2 filas)
```

`alimentacion` solo guarda las especies con n0 > 0. El `LEFT JOIN` conserva las seis especies
de `resultados`; las que no tienen fila en `alimentacion` quedan con `a.especie` en `NULL`, y
`IS NULL` se queda con esas.

## 6. Conversión de CO2

```sql
SELECT c.caso,
       a.n0                 AS CO2_alimentado,
       r.n                  AS CO2_equilibrio,
       (a.n0 - r.n) / a.n0  AS X_CO2
FROM corridas AS c
JOIN alimentacion AS a ON a.corrida_id = c.corrida_id AND a.especie = 'CO2'
JOIN resultados   AS r ON r.corrida_id = c.corrida_id AND r.especie = a.especie
WHERE c.ejercicio = 's29_ej2_reformado_co2_gibbs'
  AND c.variante = 'phi_pitzer'
ORDER BY c.P_bar, a.n0;
```

```
caso           CO2_alimentado  CO2_equilibrio     X_CO2
-------------  --------------  --------------  --------
CO2=0.5 P=1               0.5        0.237109  0.525782
CO2=1 P=1                 1.0        0.492664  0.507336
CO2=2 P=1                 2.0        1.132025  0.433988
CO2=0.5 P=100             0.5        0.476896  0.046208
CO2=1 P=100               1.0        0.882424  0.117576
CO2=2 P=100               2.0        1.714155  0.142922
(6 filas)
```

`resultados` se une con dos condiciones: la misma corrida y la misma especie que la fila de
`alimentacion`.

## 7. Gas seco con más de 50 % de H2

```sql
SELECT c.caso,
       c.variante,
       SUM(CASE WHEN r.especie = 'H2' THEN r.n ELSE 0 END)
         / SUM(CASE WHEN r.especie <> 'H2O' THEN r.n ELSE 0 END) AS y_H2_seco
FROM corridas AS c
JOIN resultados AS r ON r.corrida_id = c.corrida_id
WHERE c.ejercicio = 's29_ej2_reformado_co2_gibbs'
GROUP BY c.corrida_id
HAVING SUM(CASE WHEN r.especie = 'H2' THEN r.n ELSE 0 END)
         / SUM(CASE WHEN r.especie <> 'H2O' THEN r.n ELSE 0 END) > 0.5
ORDER BY y_H2_seco DESC;
```

```
caso         variante    y_H2_seco
-----------  ----------  ---------
CO2=0.5 P=1  phi_1        0.553889
CO2=0.5 P=1  phi_pitzer   0.553876
(2 filas)
```

Cada grupo es una corrida. El primer `SUM` suma solo los moles de H2 y el segundo los de todo
menos el H2O. La condición va en `HAVING` y no en `WHERE` porque usa las sumas, que no existen
hasta que se agrupa. SQLite también acepta `HAVING y_H2_seco > 0.5`, con el alias; otros
motores de SQL piden repetir la expresión, como aquí.

## 8. La especie más sensible a φ

```sql
WITH cambio AS (
    SELECT p.caso,
           p.P_bar,
           rp.especie,
           rp.y         AS y_pitzer,
           ru.y         AS y_1,
           rp.y - ru.y  AS cambio_y,
           ROW_NUMBER() OVER (PARTITION BY p.corrida_id
                              ORDER BY ABS(rp.y - ru.y) DESC) AS lugar
    FROM corridas AS p
    JOIN corridas AS u    ON u.ejercicio = p.ejercicio
                         AND u.caso      = p.caso
                         AND u.solver    = p.solver
                         AND u.variante  = 'phi_1'
    JOIN resultados AS rp ON rp.corrida_id = p.corrida_id
    JOIN resultados AS ru ON ru.corrida_id = u.corrida_id AND ru.especie = rp.especie
    WHERE p.ejercicio = 's29_ej2_reformado_co2_gibbs'
      AND p.variante = 'phi_pitzer'
)
SELECT caso, especie, y_pitzer, y_1, cambio_y
FROM cambio
WHERE lugar = 1
ORDER BY P_bar, caso;
```

```
caso           especie  y_pitzer       y_1   cambio_y
-------------  -------  --------  --------  ---------
CO2=0.5 P=1    H2       0.514023  0.514043  -0.000019
CO2=1 P=1      H2       0.435753  0.435772  -0.000018
CO2=2 P=1      H2       0.321785  0.321804  -0.000018
CO2=0.5 P=100  H2       0.141232  0.144050  -0.002818
CO2=1 P=100    H2       0.115814  0.118223  -0.002409
CO2=2 P=100    H2       0.089938  0.091858  -0.001921
(6 filas)
```

Son tres pasos. El self-join pone en la misma fila la corrida con φ de Pitzer (`p`) y la del
mismo caso con φ = 1 (`u`), cada una con sus fracciones mol. `ROW_NUMBER()` numera las
especies de cada caso de mayor a menor cambio absoluto. La consulta de afuera se queda con el
lugar 1. El filtro `lugar = 1` no puede ir en el `WHERE` de adentro, porque las funciones de
ventana se calculan después del `WHERE`; por eso hace falta el `WITH`.
