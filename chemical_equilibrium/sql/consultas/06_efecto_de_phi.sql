-- 06 · Efecto de phi (Pitzer contra 1) en cada caso
-- Pregunta: ¿cuánto cambian los indicadores de cada caso al usar phi de Pitzer en vez de phi = 1?
-- Concepto: self-join. La tabla corridas se une consigo misma con dos alias:
--           p es la corrida con phi de Pitzer y u la del MISMO caso con phi = 1.
--           Cada una trae sus indicadores (ip, iu) y se restan en la misma fila.

SELECT p.caso,
       ip.nombre                                 AS indicador,
       ip.valor                                  AS con_phi_pitzer,
       iu.valor                                  AS con_phi_1,
       ip.valor - iu.valor                       AS diferencia,
       100.0 * (ip.valor - iu.valor) / iu.valor  AS diferencia_pct
FROM corridas AS p
JOIN corridas AS u     ON u.ejercicio = p.ejercicio
                      AND u.caso      = p.caso
                      AND u.solver    = p.solver
                      AND u.variante  = 'phi_1'
JOIN indicadores AS ip ON ip.corrida_id = p.corrida_id
JOIN indicadores AS iu ON iu.corrida_id = u.corrida_id AND iu.nombre = ip.nombre
WHERE p.ejercicio = 's29_ej2_reformado_co2_gibbs'
  AND p.variante = 'phi_pitzer'
ORDER BY p.P_bar, p.corrida_id, ip.nombre;
