-- 01 · Las corridas de un ejercicio
-- Pregunta: ¿qué corridas guardó el reformado de CH4 con H2O y CO2 (S29, Ejercicio 2)?
-- Concepto: SELECT elige las columnas, FROM la tabla, WHERE las filas y ORDER BY el orden.
--           Sin WHERE salen las corridas de todos los ejercicios.

SELECT corrida_id, caso, variante, T_K, P_bar, n_total_gas
FROM corridas
WHERE ejercicio = 's29_ej2_reformado_co2_gibbs'
ORDER BY P_bar, corrida_id;
