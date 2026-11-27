-- 02 · Moles y fracción mol de cada especie por corrida
-- Pregunta: ¿cuántos moles y qué fracción mol tiene cada especie en cada corrida?
-- Concepto: JOIN une dos tablas con la columna que comparten (corrida_id).
--           "AS c" y "AS r" son alias: nombres cortos para no repetir el de la tabla.
--           El caso está en corridas y los moles en resultados; ninguna tabla sola responde.

SELECT c.caso, r.especie, c.variante, r.n, r.y, r.phi
FROM corridas AS c
JOIN resultados AS r ON r.corrida_id = c.corrida_id
WHERE c.ejercicio = 's29_ej2_reformado_co2_gibbs'
ORDER BY c.P_bar, c.caso, r.especie, c.variante DESC;
