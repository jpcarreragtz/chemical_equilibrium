-- 05 · Cambio de X_CH4 respecto al CO2 alimentado anterior, por presión
-- Pregunta: al subir el CO2 alimentado, ¿cuánto cambia X_CH4 respecto al valor anterior?
-- Concepto: función de ventana. LAG(valor) trae el valor de la fila anterior sin
--           juntar filas (GROUP BY sí las junta). La ventana w dice cuál es "la anterior":
--           PARTITION BY c.P_bar reinicia la cuenta en cada presión y ORDER BY a.n0
--           ordena por CO2 alimentado. La primera fila de cada presión no tiene
--           anterior: LAG da NULL.

SELECT c.P_bar,
       a.n0    AS CO2_alimentado,
       i.valor AS X_CH4,
       LAG(i.valor) OVER w           AS X_CH4_anterior,
       i.valor - LAG(i.valor) OVER w AS cambio
FROM corridas AS c
JOIN alimentacion AS a ON a.corrida_id = c.corrida_id AND a.especie = 'CO2'
JOIN indicadores  AS i ON i.corrida_id = c.corrida_id AND i.nombre  = 'X_CH4'
WHERE c.ejercicio = 's29_ej2_reformado_co2_gibbs'
  AND c.variante = 'phi_pitzer'
WINDOW w AS (PARTITION BY c.P_bar ORDER BY a.n0)
ORDER BY c.P_bar, a.n0;
