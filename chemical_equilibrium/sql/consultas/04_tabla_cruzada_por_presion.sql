-- 04 · Tabla cruzada: una fila por CO2 alimentado, columnas a 1 y a 100 bar
-- Pregunta: ¿cuánto valen X_CH4 y H2/CO a 1 y a 100 bar para cada CO2 alimentado?
-- Concepto: GROUP BY junta las filas con el mismo CO2 alimentado. CASE WHEN deja
--           pasar el valor solo si la fila es de esa presión y de ese indicador
--           (si no, da NULL), y MAX se queda con el único valor que no es NULL.
--           Así las filas se vuelven columnas (tabla cruzada o "pivote").

SELECT a.n0 AS CO2_alimentado,
       MAX(CASE WHEN c.P_bar = 1   AND i.nombre = 'X_CH4' THEN i.valor END) AS X_CH4_1_bar,
       MAX(CASE WHEN c.P_bar = 100 AND i.nombre = 'X_CH4' THEN i.valor END) AS X_CH4_100_bar,
       MAX(CASE WHEN c.P_bar = 1   AND i.nombre = 'H2_CO' THEN i.valor END) AS H2_CO_1_bar,
       MAX(CASE WHEN c.P_bar = 100 AND i.nombre = 'H2_CO' THEN i.valor END) AS H2_CO_100_bar
FROM corridas AS c
JOIN alimentacion AS a ON a.corrida_id = c.corrida_id AND a.especie = 'CO2'
JOIN indicadores  AS i ON i.corrida_id = c.corrida_id
WHERE c.ejercicio = 's29_ej2_reformado_co2_gibbs'
  AND c.variante = 'phi_pitzer'
GROUP BY a.n0
ORDER BY a.n0;
