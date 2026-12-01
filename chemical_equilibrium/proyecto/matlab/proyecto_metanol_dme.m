function proyecto_metanol_dme()
% PROYECTO_METANOL_DME  Equilibrio de la síntesis de metanol y DME.
% Proyecto final de Equilibrio Químico, Otoño 2026, Universidad Iberoamericana.
%
%   R1: CO  + 2 H2 = CH3OH
%   R2: CO2 + 3 H2 = CH3OH + H2O
%   R3: 2 CH3OH   = DME + H2O
%
% Incógnitas: los avances xi1, xi2, xi3 (mol). Ecuación de equilibrio con
% fugacidades (Smith-Van Ness ec. 13.28), con phi de cada especie EN LA MEZCLA:
%
%   K_j = prod_i ( y_i * phi_i * P / P0 )^nu_ij
%
% Gas ideal: phi_i = 1.  Gas real: Peng-Robinson con k_ij = 0.
%
% CÓMO SE USA: correr este archivo (botón Run). Para otro caso, cambiar solo
% la sección 1 (ENTRADAS) y volver a correr: todo se recalcula.
% No usa toolboxes. Unidades: T en K, P en bar, moles en mol, energía en J/mol.
% Orden de las especies en todos los vectores: CO, CO2, H2, CH3OH, H2O, DME.

%% 1. ENTRADAS (lo único que hay que editar)
T_ref  = 500;                      % K
P_ref  = 50;                       % bar
n0_ref = [20; 5; 50; 0; 0; 0];     % mol: CO, CO2, H2, CH3OH, H2O, DME

T_casos = [450 500 550 600];       % K   (a P_ref y n0_ref)
P_casos = [10 30 50 70];           % bar (a T_ref y n0_ref)
R_casos = [1.5 2.0 2.5 3.0];       % H2/CO; CO y CO2 fijos, solo cambia H2
                                   % (2.5 es la referencia)
T_barrido = 450:10:600;            % barridos finos para las figuras
P_barrido = 10:5:70;
R_barrido = 1.5:0.25:3.0;

%% 2. DATOS Y FUENTES
d = datos();

fprintf('\n==============================================================\n');
fprintf(' EQUILIBRIO DE LA SÍNTESIS DE METANOL Y DME\n');
fprintf('==============================================================\n');
fprintf('Referencia: %g K, %g bar; alimentación (mol): CO %g, CO2 %g, H2 %g\n', ...
    T_ref, P_ref, n0_ref(1), n0_ref(2), n0_ref(3));

%% 3. CONSTANTES DE EQUILIBRIO
fprintf('\n--- CONSTANTES DE EQUILIBRIO, K = exp(-dG/RT) ---\n');
fprintf('JANAF tabula cada 100 K: a otras T se interpola linealmente.\n\n');
fprintf('%6s %4s %12s %12s %12s %10s\n', 'T (K)', 'rxn', 'dG (kJ/mol)', 'dH (kJ/mol)', 'K', 'ln K');
T_tabla = unique([400, T_casos, 600]);
for T = T_tabla
    [lnK, dG, dH] = constantes(d, T);
    for j = 1:3
        fprintf('%6g %4s %12.3f %12.3f %12.3e %10.4f\n', T, sprintf('R%d', j), ...
            dG(j)/1000, dH(j)/1000, exp(lnK(j)), lnK(j));
    end
end

%% 4. CASOS DE LA TABLA 1
nT = numel(T_casos); nP = numel(P_casos); nR = numel(R_casos);
for k = 1:nT
    casosT(k) = correr(d, sprintf('%g K', T_casos(k)), n0_ref, T_casos(k), P_ref); %#ok<AGROW>
end
for k = 1:nP
    casosP(k) = correr(d, sprintf('%g bar', P_casos(k)), n0_ref, T_ref, P_casos(k)); %#ok<AGROW>
end
for k = 1:nR
    n0 = n0_ref; n0(3) = R_casos(k) * n0_ref(1);
    casosR(k) = correr(d, sprintf('H2/CO = %g', R_casos(k)), n0, T_ref, P_ref); %#ok<AGROW>
end
ref = correr(d, 'referencia', n0_ref, T_ref, P_ref);

imprimir_estudio(sprintf('EFECTO DE LA TEMPERATURA (%g bar)', P_ref), casosT);
imprimir_estudio(sprintf('EFECTO DE LA PRESIÓN (%g K)', T_ref), casosP);
imprimir_estudio(sprintf('EFECTO DE H2/CO (%g K, %g bar; CO y CO2 fijos)', T_ref, P_ref), casosR);

todos = [casosT, casosP, casosR];
imprimir_pr(todos);
imprimir_condensacion(d, todos);

%% 5. BARRIDOS FINOS (para las figuras)
for k = 1:numel(T_barrido)
    barT(k) = correr(d, '', n0_ref, T_barrido(k), P_ref); %#ok<AGROW>
end
for k = 1:numel(P_barrido)
    barP(k) = correr(d, '', n0_ref, T_ref, P_barrido(k)); %#ok<AGROW>
end
for k = 1:numel(R_barrido)
    n0 = n0_ref; n0(3) = R_barrido(k) * n0_ref(1);
    barR(k) = correr(d, '', n0, T_ref, P_ref); %#ok<AGROW>
end

%% 6. VALIDACIONES
validar(d, [todos, barT, barP, barR], todos, casosT, casosP, ref, T_ref, P_ref, n0_ref);

%% 7. FIGURAS Y ARCHIVO DE RESULTADOS
carpeta = fullfile(fileparts(mfilename('fullpath')), 'salidas_matlab');
if ~exist(carpeta, 'dir'), mkdir(carpeta); end
figuras(d, carpeta, T_casos, casosT, T_barrido, barT, P_casos, casosP, P_barrido, barP, ...
    R_casos, casosR, R_barrido, barR);
guardar_csv(fullfile(carpeta, 'resultados_casos_matlab.csv'), todos);
fprintf('\nFiguras y resultados guardados en: %s\n', carpeta);


% =========================================================================
% DATOS
% =========================================================================
function d = datos()
% Todos los datos del modelo, con su fuente. Leídos el 2026-11-30.
d.sp   = {'CO', 'CO2', 'H2', 'CH3OH', 'H2O', 'DME'};
d.R    = 8.314;        % J/(mol K), para dG y K
d.Rcm3 = 83.14;        % cm3 bar/(mol K), para Peng-Robinson
d.T0   = 298.15;       % K
d.P0   = 1;            % bar, presión estándar

% Coeficientes estequiométricos nu(i,j): especie i, reacción j
d.nu = [-1  0  0;      % CO
         0 -1  0;      % CO2
        -2 -3  0;      % H2
         1  1 -2;      % CH3OH
         0  1  1;      % H2O
         0  0  1];     % DME
% Átomos de C, H y O (renglones) en cada especie (columnas)
d.atomos = [1 1 0 1 0 2;
            0 0 2 4 2 6;
            1 2 0 1 1 1];

% --- NIST-JANAF Thermochemical Tables (SRD 13), https://janaf.nist.gov/
%     Tablas C-093 (CO), C-095 (CO2), H-050 (H2, referencia), H-064 (H2O).
%     dGf y dHf en kJ/mol; columnas = 400, 500 y 600 K.
d.janaf.T   = [400 500 600];
d.janaf.idx = [1 2 3 5];                      % CO, CO2, H2, H2O
d.janaf.dGf = [-146.338 -155.414 -164.486;
               -394.675 -394.939 -395.182;
                  0        0        0;
               -223.901 -219.051 -214.007];
d.janaf.dHf = [-110.102 -110.003 -110.150;
               -393.583 -393.666 -393.803;
                  0        0        0;
               -242.846 -243.826 -244.758];
d.janaf.logKf = [19.110 16.236 14.320;        % solo para validar K
                 51.539 41.259 34.404;
                  0      0      0;
                 29.238 22.884 18.631];

% --- Smith, Van Ness y Abbott, 7a ed. Tablas C.1, C.2 y C.4.
%     Cp/R = A + B*T + C*T^2 + D*T^-2, renglón [A B C D]
d.cp.C    = [1.771  0.771e-3  0         -0.867e5];   % grafito
d.cp.H2   = [3.249  0.422e-3  0          0.083e5];
d.cp.O2   = [3.639  0.506e-3  0         -0.227e5];
d.cp.MeOH = [2.211 12.216e-3 -3.450e-6   0      ];
d.MeOH.Hf = -200660;   % J/mol, gas, 298.15 K
d.MeOH.Gf = -161960;   % J/mol

% --- DME (no está en JANAF ni en Smith-Van Ness)
%     dHf: NIST Chemistry WebBook (SRD 69), dimethyl ether, gas.
%     S y Cp: Chao, Hall, Marsh y Wilhoit (1986), J. Phys. Chem. Ref. Data 15(4), 1369.
%     Entropías de los elementos a 298.15 K: JANAF C-002, H-050 y O-029.
d.DME.Hf   = -184100;                                  % J/mol
d.DME.S298 = 267.34;                                   % J/(mol K)
d.elem.S298 = [5.740 130.680 205.147];                 % C(grafito), H2, O2
d.DME.T_tab  = [298.15 300 400 500 600 700];           % K
d.DME.Cp_tab = [65.57 65.80 78.68 91.36 102.86 113.03];% J/(mol K)
% Ajuste cuadrático de Cp/R a esos 6 puntos (coeficientes a 6 cifras;
% la validación 5 rehace el ajuste con polyfit y comprueba que coincide)
d.DME.cp = [2.47094 1.97822e-2 -5.53126e-6 0];
% dGf,298 = dHf - T0*dSf, con dSf = S(DME) - [2 S(C) + 3 S(H2) + 1/2 S(O2)]
% (la validación 5 rehace esta cuenta)
d.DME.Gf = -112915.6;                                  % J/mol
% Para validar dGf(T) del DME sin el ajuste de Cp (400, 500 y 600 K):
d.DME.val_T = [400 500 600];
d.DME.val_H = [21683 30193 39915];     % H(T) - H(0), J/mol (Chao)
d.DME.val_H298 = 14344;                % H(298.15) - H(0), J/mol (Chao)
d.DME.val_S = [288.42 307.36 325.05];  % J/(mol K) (Chao)
d.elem.val_H = [1.039 2.365 3.943;     % H - H(298.15), kJ/mol: C(grafito)
                2.959 5.882 8.811;     % H2
                3.025 6.084 9.244];    % O2   (JANAF)
d.elem.val_S = [  8.713  11.662  14.533;
                139.216 145.737 151.077;
                213.871 220.693 226.451];

% --- Propiedades críticas: Tabla B.1 de Smith-Van Ness; DME de
%     Wu, Zhou y Lemmon (2011), J. Phys. Chem. Ref. Data 40(2), 023104.
d.Tc = [132.9; 304.2; 33.19; 512.6; 647.1; 400.378];    % K
d.Pc = [34.99; 73.83; 13.13; 80.97; 220.55; 53.368];    % bar
d.w  = [0.048; 0.224; -0.216; 0.564; 0.345; 0.196];

% --- Antoine del NIST WebBook: log10(Psat/bar) = A - B/(T + C)
%     renglón [A B C Tmin Tmax]; solo para el indicador de condensación.
d.antoine.MeOH = [5.15853 1569.613  -34.846 353.5 512.63];
d.antoine.H2O  = [3.55959  643.748 -198.043 379.0 573.0];


% =========================================================================
% dGf(T), dHf(T) Y CONSTANTES DE EQUILIBRIO
% =========================================================================
function v = icph(d, T, c)
% Integral de (Cp/R) dT de T0 a T, con c = [A B C D]
T0 = d.T0;
v = c(1)*(T - T0) + c(2)/2*(T^2 - T0^2) + c(3)/3*(T^3 - T0^3) - c(4)*(1/T - 1/T0);

function v = icps(d, T, c)
% Integral de (Cp/R) dT/T de T0 a T
T0 = d.T0;
v = c(1)*log(T/T0) + c(2)*(T - T0) + c(3)/2*(T^2 - T0^2) - c(4)/2*(1/T^2 - 1/T0^2);

function [G, H] = formacion_1318(d, T, Hf, Gf, dcp)
% Ecuación 13.18 de Smith-Van Ness aplicada a una reacción de formación:
%   dG/RT = (dG0 - dH0)/(R T0) + dH0/(R T) + ICPH/T - ICPS
%   dH(T) = dH0 + R * ICPH
ih = icph(d, T, dcp);
is_ = icps(d, T, dcp);
G = d.R * T * ((Gf - Hf)/(d.R*d.T0) + Hf/(d.R*T) + ih/T - is_);
H = Hf + d.R * ih;

function [g, h, interpolado] = formacion(d, T)
% dGf(T) y dHf(T) en J/mol de las 6 especies.
%   CO, CO2, H2, H2O: JANAF (tabulado o interpolado linealmente).
%   CH3OH y DME: reacción de formación con la ec. 13.18.
if T < d.janaf.T(1) || T > d.janaf.T(end)
    error('T = %g K queda fuera de la tabla JANAF capturada (%g a %g K).', ...
        T, d.janaf.T(1), d.janaf.T(end));
end
g = zeros(6, 1); h = zeros(6, 1);
for k = 1:4
    i = d.janaf.idx(k);
    g(i) = 1000 * interp1(d.janaf.T, d.janaf.dGf(k, :), T);
    h(i) = 1000 * interp1(d.janaf.T, d.janaf.dHf(k, :), T);
end
interpolado = ~any(abs(d.janaf.T - T) < 1e-9);
% CH3OH: C(grafito) + 2 H2 + 1/2 O2 -> CH3OH
dcp = d.cp.MeOH - (d.cp.C + 2*d.cp.H2 + 0.5*d.cp.O2);
[g(4), h(4)] = formacion_1318(d, T, d.MeOH.Hf, d.MeOH.Gf, dcp);
% DME: 2 C(grafito) + 3 H2 + 1/2 O2 -> DME
dcp = d.DME.cp - (2*d.cp.C + 3*d.cp.H2 + 0.5*d.cp.O2);
[g(6), h(6)] = formacion_1318(d, T, d.DME.Hf, d.DME.Gf, dcp);

function [lnK, dG, dH, interpolado] = constantes(d, T)
% dG_j = sum_i nu_ij dGf_i(T);  K_j = exp(-dG_j/(R T))
[g, h, interpolado] = formacion(d, T);
dG  = d.nu' * g;
dH  = d.nu' * h;
lnK = -dG / (d.R * T);


% =========================================================================
% PENG-ROBINSON: COEFICIENTES DE FUGACIDAD EN LA MEZCLA (k_ij = 0)
% =========================================================================
function [phi, Z, nraices] = pr_phi(d, y, T, P)
R = d.Rcm3;
kappa = 0.37464 + 1.54226*d.w - 0.26992*d.w.^2;
a_i = 0.45724 * R^2 * d.Tc.^2 ./ d.Pc .* (1 + kappa.*(1 - sqrt(T./d.Tc))).^2;
b_i = 0.07780 * R * d.Tc ./ d.Pc;
ra = sqrt(a_i);
s  = y' * ra;                 % sum_j y_j sqrt(a_j)
a  = s^2;                     % sum_i sum_j y_i y_j sqrt(a_i a_j)
b  = y' * b_i;
A  = a * P / (R*T)^2;
B  = b * P / (R*T);
% Z^3 - (1-B) Z^2 + (A - 3B^2 - 2B) Z - (A B - B^2 - B^3) = 0
r = roots([1, -(1 - B), A - 3*B^2 - 2*B, -(A*B - B^2 - B^3)]);
r = real(r(abs(imag(r)) < 1e-9));
r = sort(r(r > B));
Z = r(end);                   % raíz mayor: vapor
nraices = numel(r);
q = sqrt(2);
lnphi = b_i/b*(Z - 1) - log(Z - B) ...
      - A/(2*q*B) * (2*ra*s/a - b_i/b) * log((Z + (1 + q)*B)/(Z + (1 - q)*B));
phi = exp(lnphi);

function [phi, Z, nraices] = fugacidad(d, y, T, P, modelo)
% modelo: 'ideal' (phi = 1) o 'PR'
if strcmp(modelo, 'ideal')
    phi = ones(6, 1); Z = 1; nraices = 1;
else
    [phi, Z, nraices] = pr_phi(d, y, T, P);
end


% =========================================================================
% BALANCES MOLARES Y SOLUCIÓN NUMÉRICA
% =========================================================================
function r = residuales(d, xi, n0, lnK, T, P, modelo)
% r_j = sum_i nu_ij ln( y_i phi_i P / P0 ) - ln K_j     (una por reacción)
n = n0 + d.nu * xi;
y = n / sum(n);
phi = fugacidad(d, y, T, P, modelo);
r = d.nu' * log(y .* phi * P / d.P0) - lnK;

function J = jacobiano(d, xi, n0, T, P, modelo)
% dr_j/dxi_k = sum_i nu_ij nu_ik / n_i - delta_j delta_k / n_total
%              + sum_i nu_ij dln(phi_i)/dxi_k
% La parte ideal es exacta; la de phi (solo PR) va por diferencias centrales.
n = n0 + d.nu * xi;
nt = sum(n);
delta = sum(d.nu, 1)';
J = d.nu' * (d.nu ./ repmat(n, 1, 3)) - (delta * delta') / nt;
if strcmp(modelo, 'PR')
    h = 1e-6 * nt;
    for k = 1:3
        na = n + h * d.nu(:, k);
        nb = n - h * d.nu(:, k);
        pa = pr_phi(d, na / sum(na), T, P);
        pb = pr_phi(d, nb / sum(nb), T, P);
        J(:, k) = J(:, k) + d.nu' * (log(pa ./ pb) / (2*h));
    end
end

function [xi, rmax, iter] = newton(d, xi, n0, lnK, T, P, modelo)
% Newton amortiguado: el paso se recorta a la mitad hasta que todas las
% n_i > 0 y la norma del residual baja.
r = residuales(d, xi, n0, lnK, T, P, modelo);
for iter = 1:200
    if max(abs(r)) < 1e-10, break; end
    dx = -jacobiano(d, xi, n0, T, P, modelo) \ r;
    lam = 1; aceptado = false;
    while lam > 1e-12
        xn = xi + lam * dx;
        if min(n0 + d.nu * xn) > 0
            rn = residuales(d, xn, n0, lnK, T, P, modelo);
            if norm(rn) < norm(r), aceptado = true; break; end
        end
        lam = lam / 2;
    end
    if ~aceptado, break; end
    xi = xn; r = rn;
end
rmax = max(abs(r));

function xi0 = punto_inicial(d, n0)
% Punto inicial factible (todas las n_i > 0). Con solo alimentación hay ln(0).
xi0 = [0.5*n0(1); 0; 0.1*n0(1)];
if min(n0 + d.nu * xi0) > 1e-3 * sum(n0), return; end
% Respaldo: promedio de puntos factibles al azar (la región es convexa)
pts = puntos_factibles(d, n0, 200, 0);
xi0 = mean(pts, 2);

function pts = puntos_factibles(d, n0, cuantos, semilla)
% Avances al azar con todas las n_i > 0.001 * n_total,0 (columnas de pts)
rng(semilla);
C  = d.atomos(1, :) * n0;                 % moles de carbono
lo = [-C; -C; -n0(6)];
hi = [n0(1); n0(2); C/2];
pts = zeros(3, cuantos); k = 0;
while k < cuantos
    xi = lo + (hi - lo) .* rand(3, 1);
    if min(n0 + d.nu * xi) > 1e-3 * sum(n0)
        k = k + 1; pts(:, k) = xi;
    end
end

function s = resolver(d, n0, T, P, modelo, xi0, lnK)
% Resuelve un caso con un modelo y calcula todo lo que se reporta.
[xi, rmax, iter] = newton(d, xi0, n0, lnK, T, P, modelo);
n = n0 + d.nu * xi;
y = n / sum(n);
[phi, Z, nraices] = fugacidad(d, y, T, P, modelo);
s.modelo = modelo; s.xi = xi; s.n = n; s.y = y; s.ntot = sum(n);
s.phi = phi; s.Z = Z; s.nraices = nraices;
s.Kphi = exp(d.nu' * log(phi));
s.rmax = rmax; s.iter = iter;
s.converge = (rmax < 1e-8) && (min(n) > 0);
% Indicadores
C0 = n0(1) + n0(2);
productos = n(4) + n(5) + n(6);
s.X_CO   = (n0(1) - n(1)) / n0(1);
s.X_CO2  = (n0(2) - n(2)) / n0(2);       % negativa = se forma CO2
s.Y_MeOH = n(4) / C0;
s.Y_DME  = 2*n(6) / C0;
s.S_MeOH = n(4) / productos;
s.S_DME  = n(6) / productos;
s.S_H2O  = n(5) / productos;
s.S_DME_C = 2*n(6) / (n(4) + 2*n(6));
% Indicador de condensación D = sum y_i P / Psat_i (solo si T < Tc)
[s.D, s.D_MeOH, s.D_H2O] = indicador_D(d, y, T, P);

function [D, tM, tW] = indicador_D(d, y, T, P)
tM = 0; tW = 0;
if T < d.Tc(4), tM = y(4) * P / psat(d.antoine.MeOH, T); end
if T < d.Tc(5), tW = y(5) * P / psat(d.antoine.H2O, T); end
D = tM + tW;

function p = psat(c, T)
p = 10^(c(1) - c(2)/(T + c(3)));

function c = correr(d, etiqueta, n0, T, P)
% Un caso con los dos modelos: primero gas ideal, y su solución es el
% punto inicial de Peng-Robinson.
lnK = constantes(d, T);
c.etiqueta = etiqueta; c.T = T; c.P = P; c.n0 = n0; c.lnK = lnK;
c.id = resolver(d, n0, T, P, 'ideal', punto_inicial(d, n0), lnK);
c.pr = resolver(d, n0, T, P, 'PR', c.id.xi, lnK);


% =========================================================================
% TABLAS EN PANTALLA
% =========================================================================
function imprimir_estudio(titulo, casos)
fprintf('\n--- %s ---\n', titulo);
fprintf('Un avance negativo es una reacción en reversa; X_CO2 < 0 = se forma CO2.\n\n');
fprintf('%-14s %-6s %8s %8s %8s %7s %7s %7s %7s %7s %7s\n', 'caso', 'modelo', ...
    'xi1', 'xi2', 'xi3', 'X_CO', 'X_CO2', 'n_MeOH', 'n_DME', 'Y_MeOH', 'Y_DME');
for k = 1:numel(casos)
    c = casos(k);
    renglon(c.etiqueta, 'ideal', c.id);
    renglon('', 'PR', c.pr);
end
fprintf('\n%-14s %-6s %7s %7s %7s %8s | %7s %7s %7s %7s %7s %7s\n', 'caso', 'modelo', ...
    'S_MeOH', 'S_DME', 'S_H2O', 'S_DME(C)', 'n_CO', 'n_CO2', 'n_H2', 'n_MeOH', 'n_H2O', 'n_DME');
for k = 1:numel(casos)
    c = casos(k);
    renglon2(c.etiqueta, 'ideal', c.id);
    renglon2('', 'PR', c.pr);
end

function renglon(et, modelo, s)
fprintf('%-14s %-6s %8.4f %8.4f %8.4f %7.4f %7.4f %7.4f %7.4f %7.4f %7.4f\n', et, modelo, ...
    s.xi(1), s.xi(2), s.xi(3), s.X_CO, s.X_CO2, s.n(4), s.n(6), s.Y_MeOH, s.Y_DME);

function renglon2(et, modelo, s)
fprintf('%-14s %-6s %7.4f %7.4f %7.4f %8.4f | %7.4f %7.4f %7.4f %7.4f %7.4f %7.4f\n', et, modelo, ...
    s.S_MeOH, s.S_DME, s.S_H2O, s.S_DME_C, s.n(1), s.n(2), s.n(3), s.n(4), s.n(5), s.n(6));

function imprimir_pr(casos)
fprintf('\n--- PENG-ROBINSON: Z, phi EN LA MEZCLA Y K_phi ---\n');
fprintf('K_j = K_phi,j * K_y,j * (P/P0)^delta_j\n\n');
fprintf('%-14s %7s %7s %7s %7s %7s %7s %7s %7s %7s %7s\n', 'caso', 'Z', ...
    'phiCO', 'phiCO2', 'phiH2', 'phiMeOH', 'phiH2O', 'phiDME', 'Kphi1', 'Kphi2', 'Kphi3');
for k = 1:numel(casos)
    s = casos(k).pr;
    fprintf('%-14s %7.4f %7.4f %7.4f %7.4f %7.4f %7.4f %7.4f %7.4f %7.4f %7.4f\n', ...
        casos(k).etiqueta, s.Z, s.phi(1), s.phi(2), s.phi(3), s.phi(4), s.phi(5), s.phi(6), ...
        s.Kphi(1), s.Kphi(2), s.Kphi(3));
end

function imprimir_condensacion(d, casos)
fprintf('\n--- INDICADOR DE CONDENSACIÓN ---\n');
fprintf('D = suma de y_i*P/Psat_i sobre metanol y agua (solo si T < Tc).\n');
fprintf('D >= 1 indica posible fase líquida. Criterio aproximado (Raoult).\n\n');
fprintf('%-14s %9s %9s %s\n', 'caso', 'D ideal', 'D PR', 'aviso');
for k = 1:numel(casos)
    c = casos(k); aviso = '';
    if c.pr.D >= 1 || c.id.D >= 1, aviso = 'posible líquido'; end
    if c.T > d.antoine.H2O(5) && c.T < d.Tc(5)
        aviso = [aviso ' (Antoine del agua extrapolado)']; %#ok<AGROW>
    end
    fprintf('%-14s %9.4f %9.4f %s\n', c.etiqueta, c.id.D, c.pr.D, aviso);
end


% =========================================================================
% VALIDACIONES
% =========================================================================
function validar(d, todos, tabla1, casosT, casosP, ref, T_ref, P_ref, n0_ref)
fprintf('\n--- VALIDACIONES ---\n');
nPass = 0; nFail = 0;

% 1. Balance de elementos
err = 0;
for k = 1:numel(todos)
    b0 = d.atomos * todos(k).n0;
    err = max([err; abs(d.atomos*todos(k).id.n - b0); abs(d.atomos*todos(k).pr.n - b0)]);
end
[nPass, nFail] = veredicto(err < 1e-9, nPass, nFail, ...
    sprintf('1. Balance de C, H y O: máx |entrada - salida| = %.1e mol', err));

% 2. Factibilidad
nmin = inf; sy = 0;
for k = 1:numel(todos)
    nmin = min([nmin; todos(k).id.n; todos(k).pr.n]);
    sy = max([sy, abs(sum(todos(k).id.y) - 1), abs(sum(todos(k).pr.y) - 1)]);
end
[nPass, nFail] = veredicto(nmin > 0 && sy < 1e-12, nPass, nFail, ...
    sprintf('2. Factibilidad: mínima n_i = %.4e mol; máx |suma y - 1| = %.1e', nmin, sy));

% 3. Convergencia y unicidad (8 arranques al azar por caso de la Tabla 1)
rmax = 0;
for k = 1:numel(todos)
    rmax = max([rmax, todos(k).id.rmax, todos(k).pr.rmax]);
end
dif = 0; rpeor = 0;
for k = 1:numel(tabla1)
    c = tabla1(k);
    pts = puntos_factibles(d, c.n0, 8, 1);
    for m = 1:8
        [x1, r1] = newton(d, pts(:, m), c.n0, c.lnK, c.T, c.P, 'ideal');
        [x2, r2] = newton(d, pts(:, m), c.n0, c.lnK, c.T, c.P, 'PR');
        dif = max([dif; abs(x1 - c.id.xi); abs(x2 - c.pr.xi)]);
        rpeor = max([rpeor, r1, r2]);
    end
end
[nPass, nFail] = veredicto(rmax < 1e-8 && rpeor < 1e-8 && dif < 1e-6, nPass, nFail, ...
    sprintf('3. Convergencia: máx |r_j| = %.1e; 8 arranques al azar: dif. de xi = %.1e mol', ...
    max(rmax, rpeor), dif));

% 4. K de la WGS (K1/K2) contra log Kf de JANAF
difmax = 0;
for k = 1:3
    lnK = constantes(d, d.janaf.T(k));
    Kwgs = exp(lnK(1) - lnK(2));
    Kjan = 10^(d.janaf.logKf(2, k) - d.janaf.logKf(1, k) - d.janaf.logKf(4, k));
    difmax = max(difmax, abs(Kwgs/Kjan - 1));
    fprintf('      %g K: K1/K2 = %.3f; JANAF (log Kf) = %.3f\n', d.janaf.T(k), Kwgs, Kjan);
end
[nPass, nFail] = veredicto(difmax < 0.005, nPass, nFail, ...
    sprintf('4. K de la WGS contra JANAF: dif. máxima = %.3f %%', 100*difmax));

% 5. Datos del DME
dSf = d.DME.S298 - (2*d.elem.S298(1) + 3*d.elem.S298(2) + 0.5*d.elem.S298(3));
Gf_calc = d.DME.Hf - d.T0 * dSf;
[nPass, nFail] = veredicto(abs(Gf_calc - d.DME.Gf) < 0.1, nPass, nFail, ...
    sprintf('5. dGf,298 del DME = dHf - T0*dSf = %.1f J/mol (dato usado: %.1f)', Gf_calc, d.DME.Gf));
p = polyfit(d.DME.T_tab, d.DME.Cp_tab / d.R, 2);       % rehace el ajuste de Cp/R
difcp = max(abs([p(3) p(2) p(1)] ./ d.DME.cp(1:3) - 1));
errcp = max(abs(d.R * polyval(p, d.DME.T_tab) - d.DME.Cp_tab));
[nPass, nFail] = veredicto(difcp < 1e-5, nPass, nFail, ...
    sprintf('5. Ajuste de Cp del DME: polyfit reproduce los coeficientes (dif. %.1e); error máx. %.2f J/(mol K)', difcp, errcp));
for k = 1:3
    T = d.DME.val_T(k);
    g = formacion(d, T);
    dH = d.DME.Hf + d.DME.val_H(k) - d.DME.val_H298 ...
        - 1000*(2*d.elem.val_H(1, k) + 3*d.elem.val_H(2, k) + 0.5*d.elem.val_H(3, k));
    dS = d.DME.val_S(k) - (2*d.elem.val_S(1, k) + 3*d.elem.val_S(2, k) + 0.5*d.elem.val_S(3, k));
    directo = dH - T*dS;
    fprintf('      [info] dGf DME a %g K: ec. 13.18 = %.1f; directo = %.1f; dif. = %+.1f J/mol\n', ...
        T, g(6), directo, g(6) - directo);
end

% 6. Límite de gas ideal (P = 0.01 bar): PR debe dar phi = 1 y los mismos avances
bajo = correr(d, '', n0_ref, T_ref, 0.01);
dphi = max(abs(bajo.pr.phi - 1));
dxi  = max(abs(bajo.pr.xi - bajo.id.xi));
[nPass, nFail] = veredicto(dphi < 1e-4 && dxi < 1e-5, nPass, nFail, ...
    sprintf('6. Límite de gas ideal a 0.01 bar: máx |phi - 1| = %.1e; dif. de xi = %.1e mol', dphi, dxi));

% 7. Tendencias: X_CO baja con T y sube con P (exotérmicas, menos moles de gas)
xT = zeros(1, numel(casosT)); xP = zeros(1, numel(casosP));
for k = 1:numel(casosT), xT(k) = casosT(k).pr.X_CO; end
for k = 1:numel(casosP), xP(k) = casosP(k).pr.X_CO; end
[nPass, nFail] = veredicto(all(diff(xT) < 0) && all(diff(xP) > 0), nPass, nFail, ...
    sprintf('7. Tendencias: X_CO de %.4f a %.4f al subir T; de %.4f a %.4f al subir P', ...
    xT(1), xT(end), xP(1), xP(end)));

% 8. Valores de control (calculados aparte en Python con los mismos datos)
if T_ref == 500 && P_ref == 50 && isequal(n0_ref, [20; 5; 50; 0; 0; 0])
    K500 = exp(constantes(d, 500));
    e = [K500' ./ [5.652e-3 4.104e-5 23.50], ...
         ref.id.xi' ./ [19.674 -3.505 7.518], ...
         ref.pr.xi' ./ [19.705 -3.148 7.655], ...
         ref.pr.Z / 0.9736, ...
         ref.pr.Kphi' ./ [0.763 0.681 1.062]];
    [nPass, nFail] = veredicto(max(abs(e - 1)) < 0.005, nPass, nFail, ...
        sprintf('8. Valores de control de la referencia: dif. máxima = %.3f %%', 100*max(abs(e - 1))));
else
    fprintf('[info] 8. Valores de control: no aplica, se cambió la referencia.\n');
end

fprintf('\nRESULTADO: %d PASS, %d FAIL\n', nPass, nFail);

function [nPass, nFail] = veredicto(ok, nPass, nFail, texto)
if ok
    fprintf('[PASS] %s\n', texto); nPass = nPass + 1;
else
    fprintf('[FAIL] %s\n', texto); nFail = nFail + 1;
end


% =========================================================================
% FIGURAS Y CSV
% =========================================================================
function figuras(d, carpeta, Tc, casosT, Tb, barT, Pc, casosP, Pb, barP, Rc, casosR, Rb, barR)
% Línea continua = Peng-Robinson; punteada = gas ideal; marcadores = Tabla 1.

% Figura 1: ln K contra 1000/T
T = Tb; L = zeros(3, numel(T));
for k = 1:numel(T), L(:, k) = constantes(d, T(k)); end
f = figure('Color', 'w');
plot(1000./T, L(1, :), '-o', 1000./T, L(2, :), '-s', 1000./T, L(3, :), '-^', 'LineWidth', 1.5);
xlabel('1000/T (K^{-1})'); ylabel('ln K'); grid on;
legend('R1: CO + 2 H_2 = CH_3OH', 'R2: CO_2 + 3 H_2 = CH_3OH + H_2O', ...
    'R3: 2 CH_3OH = DME + H_2O', 'Location', 'best');
guardar(f, carpeta, 'fig1_lnK_vs_T');

% Figuras 2 a 4: efecto de T, P y H2/CO
dos_paneles(carpeta, 'fig2_efecto_T', 'Temperatura, T (K)', Tc, casosT, Tb, barT);
dos_paneles(carpeta, 'fig3_efecto_P', 'Presión, P (bar)', Pc, casosP, Pb, barP);
dos_paneles(carpeta, 'fig4_efecto_H2_CO', 'Relación H_2/CO en la alimentación', Rc, casosR, Rb, barR);

% Figura 5: phi en la mezcla contra P
PH = zeros(6, numel(Pb));
for k = 1:numel(Pb), PH(:, k) = barP(k).pr.phi; end
f = figure('Color', 'w');
plot(Pb, PH', '-o', 'LineWidth', 1.5); hold on;
plot(Pb, ones(size(Pb)), 'k--');
xlabel('Presión, P (bar)'); ylabel('Coeficiente de fugacidad en la mezcla'); grid on;
legend('CO', 'CO_2', 'H_2', 'CH_3OH', 'H_2O', 'DME', 'gas ideal', 'Location', 'southwest');
guardar(f, carpeta, 'fig5_phi_vs_P');

function dos_paneles(carpeta, nombre, etiqueta_x, xc, casos, xb, barrido)
[XCOi, XCOp, XC2i, XC2p, Mi, Mp, Di, Dp] = extraer_series(barrido);
[cXCOi, cXCOp, cXC2i, cXC2p, cMi, cMp, cDi, cDp] = extraer_series(casos);
azul = [0.16 0.47 0.87]; naranja = [0.95 0.45 0.20]; verde = [0 0.55 0.10]; rosa = [0.93 0.47 0.69];
f = figure('Color', 'w', 'Position', [100 100 1100 420]);
subplot(1, 2, 1); hold on; grid on;
curva(xb, XCOp, XCOi, xc, cXCOp, cXCOi, azul, 'o');
curva(xb, XC2p, XC2i, xc, cXC2p, cXC2i, naranja, 's');
xlabel(etiqueta_x); ylabel('Conversión, X'); title('(a)');
legend('X de CO, PR', 'X de CO, gas ideal', 'X de CO_2, PR', 'X de CO_2, gas ideal', ...
    'Location', 'best');
subplot(1, 2, 2); hold on; grid on;
curva(xb, Mp, Mi, xc, cMp, cMi, verde, 'd');
curva(xb, Dp, Di, xc, cDp, cDi, rosa, '^');
xlabel(etiqueta_x); ylabel('Moles en el equilibrio, n (mol)'); title('(b)');
legend('CH_3OH, PR', 'CH_3OH, gas ideal', 'DME, PR', 'DME, gas ideal', 'Location', 'best');
guardar(f, carpeta, nombre);

function curva(xb, yPR, yID, xc, cPR, cID, color, marca)
% Línea continua con marcador lleno = PR; punteada con marcador hueco = gas ideal.
% Los marcadores van solo en los puntos de la Tabla 1.
plot(xb, yPR, '-',  'Color', color, 'LineWidth', 1.5);
plot(xb, yID, '--', 'Color', color, 'LineWidth', 1.5);
plot(xc, cPR, marca, 'Color', color, 'MarkerFaceColor', color, 'HandleVisibility', 'off');
plot(xc, cID, marca, 'Color', color, 'HandleVisibility', 'off');

function [XCOi, XCOp, XC2i, XC2p, Mi, Mp, Di, Dp] = extraer_series(casos)
m = numel(casos);
XCOi = zeros(1, m); XCOp = XCOi; XC2i = XCOi; XC2p = XCOi;
Mi = XCOi; Mp = XCOi; Di = XCOi; Dp = XCOi;
for k = 1:m
    XCOi(k) = casos(k).id.X_CO;  XCOp(k) = casos(k).pr.X_CO;
    XC2i(k) = casos(k).id.X_CO2; XC2p(k) = casos(k).pr.X_CO2;
    Mi(k) = casos(k).id.n(4);    Mp(k) = casos(k).pr.n(4);
    Di(k) = casos(k).id.n(6);    Dp(k) = casos(k).pr.n(6);
end

function guardar(f, carpeta, nombre)
print(f, fullfile(carpeta, [nombre '.png']), '-dpng', '-r200');

function guardar_csv(ruta, casos)
fid = fopen(ruta, 'w');
fprintf(fid, ['caso,modelo,T_K,P_bar,n0_CO,n0_CO2,n0_H2,xi1,xi2,xi3,' ...
    'n_CO,n_CO2,n_H2,n_CH3OH,n_H2O,n_DME,X_CO,X_CO2,Y_MeOH,Y_DME,' ...
    'S_MeOH,S_DME,S_H2O,S_DME_C,Z,Kphi1,Kphi2,Kphi3,D\n']);
for k = 1:numel(casos)
    c = casos(k);
    modelos = {c.id, c.pr};
    for m = 1:2
        s = modelos{m};
        fprintf(fid, '%s,%s,%g,%g,%g,%g,%g', c.etiqueta, s.modelo, c.T, c.P, c.n0(1), c.n0(2), c.n0(3));
        fprintf(fid, ',%.6f', [s.xi; s.n; s.X_CO; s.X_CO2; s.Y_MeOH; s.Y_DME; ...
            s.S_MeOH; s.S_DME; s.S_H2O; s.S_DME_C; s.Z; s.Kphi; s.D]);
        fprintf(fid, '\n');
    end
end
fclose(fid);
