-- 03 · Indicadores contra el CO2 alimentado y la presión
-- Pregunta: ¿cómo cambian X_CH4, H2/CH4 y H2/CO con el CO2 alimentado y con P?
-- Concepto: JOIN de varias tablas. La condición extra dentro de ON (a.especie = 'CO2',
--           x.nombre = 'X_CH4') deja una sola fila de esa tabla por corrida.
--           indicadores entra tres veces, con tres alias, porque cada indicador es
--           una fila distinta y aquí se quieren como tres columnas.

SELECT a.n0     AS CO2_alimentado,
       c.P_bar,
       c.variante,
       x.valor  AS X_CH4,
       h.valor  AS H2_CH4,
       hc.valor AS H2_CO,
       c.n_total_gas
FROM corridas AS c
JOIN alimentacion AS a  ON a.corrida_id  = c.corrida_id AND a.especie = 'CO2'
JOIN indicadores  AS x  ON x.corrida_id  = c.corrida_id AND x.nombre  = 'X_CH4'
JOIN indicadores  AS h  ON h.corrida_id  = c.corrida_id AND h.nombre  = 'H2_CH4'
JOIN indicadores  AS hc ON hc.corrida_id = c.corrida_id AND hc.nombre = 'H2_CO'
WHERE c.ejercicio = 's29_ej2_reformado_co2_gibbs'
ORDER BY c.P_bar, a.n0, c.variante DESC;
