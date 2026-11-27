# Práctica de SQL con la base de resultados

Ocho preguntas, de fácil a difícil, sobre los datos del reformado de CH4 con H2O y CO2
(Sesión 29, Ejercicio 2). Tú escribes la consulta. Las respuestas están aparte, en
[practica_soluciones.md](practica_soluciones.md).

## Antes de empezar

1. Llena la base corriendo el ejercicio como programa (botón ▶ de VS Code o la terminal):

       python "ejercicios/Ej. Sesion 29/s29_ej2_reformado_co2_gibbs.py"

2. Guarda tu consulta en un archivo `.sql`, por ejemplo `sql/mias/p1.sql`, y córrela:

       python sql/correr_consulta.py sql/mias/p1.sql

   Para probar algo corto sin crear un archivo:

       python sql/correr_consulta.py -c "SELECT * FROM corridas"

3. Si algo no sale, lee primero las consultas resueltas de `sql/consultas/` (de la 01 a la
   08, en ese orden). Cada una dice arriba qué concepto usa.

## Las tablas

| Tabla | Una fila es | Columnas |
|---|---|---|
| `corridas` | un equilibrio calculado | `corrida_id`, `ejercicio`, `caso`, `solver`, `variante`, `T_K`, `P_bar`, `n_total_gas`, `factible`, `fecha` |
| `alimentacion` | una especie alimentada en una corrida | `corrida_id`, `especie`, `n0` |
| `resultados` | una especie en el equilibrio de una corrida | `corrida_id`, `especie`, `fase`, `n`, `y`, `phi` |
| `multiplicadores` | el multiplicador de un elemento en una corrida | `corrida_id`, `elemento`, `lambda_RT`, `lambda_J_mol` |
| `indicadores` | un número derivado de una corrida | `corrida_id`, `nombre`, `valor` |
| `composicion` | los átomos de un elemento en una especie | `especie`, `elemento`, `atomos` |

`corrida_id` une todas las tablas menos `composicion`, que se une por `especie`. Las unidades
están en [esquema.sql](esquema.sql).

En estos datos, `ejercicio` vale `'s29_ej2_reformado_co2_gibbs'`. Hay 6 casos (CO2 alimentado
de 0.5, 1 y 2 mol, a 1 y 100 bar) y cada caso tiene dos variantes: `'phi_pitzer'` y `'phi_1'`.
Los indicadores son `X_CH4` (conversión de CH4), `H2_CH4` (mol de H2 por mol de CH4
alimentado) y `H2_CO`.

Filtra siempre por `ejercicio`: la base también guarda corridas de otros ejercicios.

## Preguntas

Cada pregunta dice cuántas filas debe tener tu resultado y un valor para que compruebes que
vas bien sin abrir las soluciones.

### 1. Corridas a 100 bar

Lista el caso y los moles totales de gas de las corridas a 100 bar con φ de Pitzer.

- Conceptos: `SELECT`, `WHERE` con `AND`.
- Comprobación: 3 filas. El caso `CO2=1 P=100` tiene 3.877785 mol.

### 2. La corrida con más gas

¿Cuál es la corrida con más moles totales de gas? Da el caso, la variante y los moles.

- Conceptos: `ORDER BY ... DESC`, `LIMIT`.
- Comprobación: 1 fila, con 6.465709 mol.

### 3. Fracción mol de H2

Da la fracción mol de H2 en cada corrida con φ = 1, de mayor a menor.

- Conceptos: `JOIN` de dos tablas, `ORDER BY`.
- Comprobación: 6 filas. La mayor es 0.514043.

### 4. Conversión mínima, máxima y promedio por presión

Para cada presión, da cuántas corridas hay y la conversión de CH4 mínima, máxima y promedio,
con φ de Pitzer.

- Conceptos: `GROUP BY`, `COUNT`, `MIN`, `MAX`, `AVG`.
- Comprobación: 2 filas. El promedio a 1 bar es 0.951017.

### 5. Especies que se forman pero no se alimentan

En la corrida del caso `CO2=1 P=1` con φ = 1, ¿qué especies están en el equilibrio pero no se
alimentaron? Da la especie y sus moles.

- Conceptos: `LEFT JOIN` y `IS NULL`. Un `JOIN` normal descarta las filas sin pareja; el
  `LEFT JOIN` las conserva y deja `NULL` en las columnas de la otra tabla.
- Comprobación: 2 filas.

### 6. Conversión de CO2

Para cada corrida con φ de Pitzer, da el CO2 alimentado, el CO2 en el equilibrio y la
conversión de CO2, (n0 − n)/n0. Ordena por presión y por CO2 alimentado.

- Conceptos: `JOIN` de tres tablas, columna calculada con alias.
- Comprobación: 6 filas. La conversión del caso `CO2=0.5 P=1` es 0.525782.

### 7. Gas seco con más de 50 % de H2

¿En qué corridas el gas seco (todo menos el H2O) tiene más de 50 % mol de H2? Da el caso, la
variante y esa fracción.

- Conceptos: `GROUP BY`, `SUM` con `CASE WHEN`, `HAVING`.
- Comprobación: 2 filas. La fracción con φ de Pitzer es 0.553876.

### 8. La especie más sensible a φ

Para cada caso, ¿qué especie cambia más su fracción mol, en valor absoluto, al pasar de φ = 1 a
φ de Pitzer? Da el caso, la especie, las dos fracciones mol y el cambio.

- Conceptos: self-join de `corridas`, `WITH`, `ROW_NUMBER() OVER (PARTITION BY ... ORDER BY ...)`.
- Comprobación: 6 filas, una por caso. El cambio del caso `CO2=0.5 P=100` es −0.002818.
