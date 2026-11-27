-- 09 · Metalización y sólidos presentes contra el H2 alimentado
-- Pregunta: en la reducción de hematita con H2 (S29, Ejercicio 3), ¿cómo cambian la
--           metalización M y los sólidos presentes con el H2 alimentado?
-- Concepto: LEFT JOIN con COALESCE, y una subconsulta con GROUP_CONCAT.
--           El caso A no alimenta H2O, así que no tiene esa fila en alimentacion. Un JOIN
--           normal quitaría el caso A; LEFT JOIN lo conserva con NULL, y COALESCE(x, 0)
--           cambia ese NULL por 0.
--           La subconsulta entre paréntesis se calcula para cada corrida: GROUP_CONCAT
--           junta en un solo texto los sólidos con n > 0.
--           c.factible = 1 deja solo los equilibrios reales.

-- a) El equilibrio real de cada caso
SELECT c.caso,
       h.n0                AS H2_alimentado,
       COALESCE(w.n0, 0.0) AS H2O_alimentada,
       m.valor             AS M_pct,
       fe.n                AS n_Fe,
       feo.n               AS n_FeO,
       (SELECT GROUP_CONCAT(s.especie, ' + ' ORDER BY s.especie)
        FROM resultados AS s
        WHERE s.corrida_id = c.corrida_id
          AND s.fase = 'solido'
          AND s.n > 0)     AS solidos_presentes
FROM corridas AS c
JOIN alimentacion      AS h   ON h.corrida_id   = c.corrida_id AND h.especie   = 'H2'
LEFT JOIN alimentacion AS w   ON w.corrida_id   = c.corrida_id AND w.especie   = 'H2O'
JOIN indicadores       AS m   ON m.corrida_id   = c.corrida_id AND m.nombre    = 'M'
JOIN resultados        AS fe  ON fe.corrida_id  = c.corrida_id AND fe.especie  = 'Fe(s)'
JOIN resultados        AS feo ON feo.corrida_id = c.corrida_id AND feo.especie = 'FeO(s)'
WHERE c.ejercicio = 's29_ej3_hematita_lagrange'
  AND c.factible = 1
ORDER BY h.n0;

-- b) El supuesto que se descartó (factible = 0) y el sólido que le sale negativo
SELECT c.caso, c.variante, r.especie, r.n
FROM corridas AS c
JOIN resultados AS r ON r.corrida_id = c.corrida_id
WHERE c.ejercicio = 's29_ej3_hematita_lagrange'
  AND c.factible = 0
  AND r.fase = 'solido'
  AND r.n <> 0
ORDER BY r.n;
