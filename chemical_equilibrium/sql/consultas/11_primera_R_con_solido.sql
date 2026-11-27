-- 11 · La primera R en la que aparece Si(s)
-- Pregunta: para cada clorosilano, ¿cuál es la R más chica del barrido en la que ya hay Si(s)?
-- Concepto: a) WHERE antes de GROUP BY: primero se quitan las corridas sin sólido y
--              luego MIN da la R más chica de las que quedan, una por clorosilano.
--           b) La fila completa de ese mínimo. MIN da el número, pero no el resto de
--              la fila. ROW_NUMBER() numera las corridas con sólido de cada clorosilano
--              de menor a mayor R, y la consulta de afuera se queda con la número 1.
--           WITH le pone nombre (barrido) a la unión de tablas para no escribirla dos veces
--           dentro de la misma sentencia.
-- Nota: es la primera R del barrido, que va a saltos. El R mínimo exacto (8.2328 para
--       SiCl4) lo calcula el ejercicio resolviendo Delta_Si = 0.

-- a) Solo la R
WITH barrido AS (
    SELECT s.especie    AS clorosilano,
           h.n0 / s.n0  AS R,
           r.n          AS n_Si_s
    FROM corridas AS c
    JOIN alimentacion AS h ON h.corrida_id = c.corrida_id AND h.especie = 'H2'
    JOIN alimentacion AS s ON s.corrida_id = c.corrida_id AND s.especie <> 'H2'
    JOIN resultados   AS r ON r.corrida_id = c.corrida_id AND r.especie = 'Si(s)'
    WHERE c.ejercicio = 's28_si_epitaxial_lagrange'
)
SELECT clorosilano,
       MIN(R)   AS primera_R_con_solido,
       COUNT(*) AS corridas_con_solido
FROM barrido
WHERE n_Si_s > 0
GROUP BY clorosilano
ORDER BY clorosilano DESC;

-- b) La fila completa: R, n_Si(s) y la prueba de fase en ese punto
WITH barrido AS (
    SELECT s.especie    AS clorosilano,
           h.n0 / s.n0  AS R,
           r.n          AS n_Si_s,
           d.valor      AS Delta_Si_gas,
           ROW_NUMBER() OVER (PARTITION BY s.especie ORDER BY h.n0 / s.n0) AS lugar
    FROM corridas AS c
    JOIN alimentacion AS h ON h.corrida_id = c.corrida_id AND h.especie = 'H2'
    JOIN alimentacion AS s ON s.corrida_id = c.corrida_id AND s.especie <> 'H2'
    JOIN resultados   AS r ON r.corrida_id = c.corrida_id AND r.especie = 'Si(s)'
    JOIN indicadores  AS d ON d.corrida_id = c.corrida_id AND d.nombre  = 'Delta_Si_gas'
    WHERE c.ejercicio = 's28_si_epitaxial_lagrange'
      AND r.n > 0
)
SELECT clorosilano, R, n_Si_s, Delta_Si_gas
FROM barrido
WHERE lugar = 1
ORDER BY clorosilano DESC;
