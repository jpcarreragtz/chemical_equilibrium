-- 08 · Una vista para comparar por alimentación
-- Pregunta: ¿cómo dejo guardada la unión corridas + alimentacion + indicadores para no reescribirla?
-- Concepto: CREATE VIEW guarda una consulta con nombre. La vista no copia datos:
--           cada vez que se usa, corre su SELECT sobre las tablas, así que siempre
--           está al día. Después se consulta como si fuera una tabla.
--           La vista tiene una fila por (corrida, especie alimentada, indicador):
--           se filtra con especie_alimentada = ... e indicador = ...

DROP VIEW IF EXISTS comparacion_alimentacion;

CREATE VIEW comparacion_alimentacion AS
SELECT c.corrida_id,
       c.ejercicio,
       c.caso,
       c.solver,
       c.variante,
       c.T_K,
       c.P_bar,
       c.factible,
       a.especie AS especie_alimentada,
       a.n0,
       i.nombre  AS indicador,
       i.valor
FROM corridas AS c
JOIN alimentacion AS a ON a.corrida_id = c.corrida_id
JOIN indicadores  AS i ON i.corrida_id = c.corrida_id;

-- Uso: H2/CO contra el CO2 alimentado, con phi de Pitzer
SELECT n0 AS CO2_alimentado, P_bar, valor AS H2_CO
FROM comparacion_alimentacion
WHERE ejercicio = 's29_ej2_reformado_co2_gibbs'
  AND variante = 'phi_pitzer'
  AND especie_alimentada = 'CO2'
  AND indicador = 'H2_CO'
ORDER BY P_bar, n0;
