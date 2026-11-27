-- 10 · n_Si(s) contra R, SiCl4 y SiCl3H lado a lado
-- Pregunta: en el Si epitaxial (S28), ¿cuánto Si(s) se deposita a cada relación
--           R = H2/clorosilano, desde SiCl4 y desde SiCl3H?
-- Concepto: tabla cruzada (como la 04) con una columna calculada como grupo.
--           alimentacion entra dos veces: h es la fila del H2 y s la del clorosilano
--           (la especie alimentada que no es H2). R = h.n0 / s.n0 no está guardada:
--           se calcula, y GROUP BY agrupa por ella. Cada grupo tiene dos corridas,
--           una por clorosilano, y CASE WHEN manda cada una a su columna.
--           Delta_Si_gas es la prueba de fase con el gas solo: Si(s) entra si es < 0.

SELECT h.n0 / s.n0 AS R,
       MAX(CASE WHEN s.especie = 'SiCl4'  AND i.nombre = 'Delta_Si_gas' THEN i.valor END) AS Delta_SiCl4,
       MAX(CASE WHEN s.especie = 'SiCl4'  AND i.nombre = 'n_Si_s'       THEN i.valor END) AS n_Si_SiCl4,
       MAX(CASE WHEN s.especie = 'SiCl3H' AND i.nombre = 'Delta_Si_gas' THEN i.valor END) AS Delta_SiCl3H,
       MAX(CASE WHEN s.especie = 'SiCl3H' AND i.nombre = 'n_Si_s'       THEN i.valor END) AS n_Si_SiCl3H
FROM corridas AS c
JOIN alimentacion AS h ON h.corrida_id = c.corrida_id AND h.especie = 'H2'
JOIN alimentacion AS s ON s.corrida_id = c.corrida_id AND s.especie <> 'H2'
JOIN indicadores  AS i ON i.corrida_id = c.corrida_id
WHERE c.ejercicio = 's28_si_epitaxial_lagrange'
GROUP BY h.n0 / s.n0
ORDER BY R;
