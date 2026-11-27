-- 07 · Balance de átomos por corrida y elemento
-- Pregunta: ¿los átomos de cada elemento que entran son los que salen? ¿Qué corridas no cierran?
-- Concepto: GROUP BY con funciones de agregado (SUM) y HAVING. WHERE filtra filas
--           ANTES de agrupar; HAVING filtra grupos DESPUÉS de sumar.
--           composicion dice cuántos átomos de cada elemento tiene cada especie:
--           átomos = moles × átomos por molécula.
--           WITH ... AS (...) le pone nombre a una consulta para usarla abajo, y
--           UNION ALL apila las filas de la alimentación (entra) y del equilibrio (sale).

-- a) El balance, corrida por corrida (S29 Ejercicio 2, con phi de Pitzer)
WITH atomos AS (
    SELECT a.corrida_id, k.elemento, a.n0 * k.atomos AS entra, 0.0 AS sale
    FROM alimentacion AS a
    JOIN composicion AS k ON k.especie = a.especie
    UNION ALL
    SELECT r.corrida_id, k.elemento, 0.0 AS entra, r.n * k.atomos AS sale
    FROM resultados AS r
    JOIN composicion AS k ON k.especie = r.especie
)
SELECT c.caso,
       t.elemento,
       SUM(t.entra)               AS entra,
       SUM(t.sale)                AS sale,
       SUM(t.sale) - SUM(t.entra) AS diferencia
FROM atomos AS t
JOIN corridas AS c ON c.corrida_id = t.corrida_id
WHERE c.ejercicio = 's29_ej2_reformado_co2_gibbs'
  AND c.variante = 'phi_pitzer'
GROUP BY c.corrida_id, t.elemento
ORDER BY c.corrida_id, t.elemento;

-- b) Las corridas que NO cierran, en toda la base (no debe salir ninguna).
--    Tolerancia relativa de 1e-9: los moles vienen de un método numérico.
WITH atomos AS (
    SELECT a.corrida_id, k.elemento, a.n0 * k.atomos AS entra, 0.0 AS sale
    FROM alimentacion AS a
    JOIN composicion AS k ON k.especie = a.especie
    UNION ALL
    SELECT r.corrida_id, k.elemento, 0.0 AS entra, r.n * k.atomos AS sale
    FROM resultados AS r
    JOIN composicion AS k ON k.especie = r.especie
)
SELECT c.ejercicio, c.caso, c.variante, t.elemento,
       SUM(t.entra)               AS entra,
       SUM(t.sale)                AS sale,
       SUM(t.sale) - SUM(t.entra) AS diferencia
FROM atomos AS t
JOIN corridas AS c ON c.corrida_id = t.corrida_id
GROUP BY c.corrida_id, t.elemento
HAVING ABS(SUM(t.sale) - SUM(t.entra)) > 1e-9 * SUM(t.entra)
ORDER BY c.corrida_id, t.elemento;
