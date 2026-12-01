$offListing
$offSymXRef offSymList
$title Pentanos en equilibrio a 800 K por multiplicadores de Lagrange - 3er parcial practico, Problema 3 (1 y 5 bar)
* =================================================================================
* Copiado de plantilla/plantilla_gibbs.gms. Par de p3_pentanos_gibbs.py.
* Ejecutar:  gams p3_pentanos_gibbs.gms        (solo la tabla: agrega lo=0)
*   Ruta completa si gams no esta en el PATH:
*   /Library/Frameworks/GAMS.framework/Versions/Current/Resources/gams p3_pentanos_gibbs.gms
*   Opcional: --salida=archivo.csv escribe los moles con todas sus cifras.
* Resultados: en la terminal y en p3_pentanos_gibbs_resultados.txt.
* Sistema: una fase gaseosa ideal con las siete especies de la tabla, a 800 K.
*   Alimentacion: 0.60 mol de n-pentano y 0.40 mol de isopentano; no se alimenta H2.
*   Dos casos independientes con la misma alimentacion: P = 1 y 5 bar (P0 = 1 bar).
* Datos: dG a 800 K de la maestra, tal cual (no JANAF ni SVA). R = 8.314 J/(mol K).
*   La tabla A(e,i) es explicita: los isomeros no se distinguen por su formula.
* METODO (CLAUDE.md): variable ln(n_i) (sin limite en 0), NLP que minimiza nG/RT y
*   luego CNS con las condiciones de Lagrange. Solver IPOPT, callado.
* =================================================================================

* ═════════════════════════════ DATOS (edita aqui) ═════════════════════════════════
Sets
   i  'especies (el texto es el nombre del enunciado)'
      / nC5 'n-pentano', iC5 'isopentano', penteno1 '1-penteno', cC5 'ciclopentano',
        cC5eno 'ciclopenteno', cC5dieno '1,3-ciclopentadieno', H2 'H2' /
   e  'elementos'  / C, H /
   pp 'presiones en bar, dos casos independientes' / 1, 5 /
   grp(i)  'grupo de cada hidrocarburo'
      / nC5 'cadena lineal', iC5 '2-metilbutano', penteno1 'C=C terminal', cC5 'anillo',
        cC5eno 'anillo con un C=C', cC5dieno 'anillo con dos C=C' /
   dobl(i) 'hidrocarburos con al menos un C=C' / penteno1, cC5eno, cC5dieno /
   cicl(i) 'moleculas ciclicas'                / cC5, cC5eno, cC5dieno /
   rx 'reacciones independientes desde n-pentano'
      / R1 'n-pentano = isopentano',
        R2 'n-pentano = 1-penteno + H2',
        R3 'n-pentano = ciclopentano + H2',
        R4 'n-pentano = ciclopenteno + 2 H2',
        R5 'n-pentano = 1,3-ciclopentadieno + 3 H2' / ;

Parameters
   dGf(i)  'dG a 800 K en J por mol (datos de la maestra)'
      / nC5 246117.98, iC5 243706.93, penteno1 265332.34, cC5 256644.96,
        cC5eno 259466.48, cC5dieno 263585.88, H2 0 /
   n0(i)   'alimentacion en mol' / nC5 0.60, iC5 0.40 /
   phi(i)  'coeficiente de fugacidad (1 = gas ideal)' ;
phi(i) = 1;

Table A(e,i) 'atomos del elemento e por molecula de i'
       nC5       iC5       penteno1  cC5       cC5eno    cC5dieno  H2
   C   5         5         5         5         5         5         0
   H   12        12        10        10        8         6         2 ;

Table nu(rx,i) 'coeficientes estequiometricos (negativo reactivo, positivo producto)'
       nC5       iC5       penteno1  cC5       cC5eno    cC5dieno  H2
   R1  -1        1
   R2  -1                  1                                       1
   R3  -1                            1                             1
   R4  -1                                      1                   2
   R5  -1                                                1         3 ;

Scalars  T  'K'   / 800 /
         P  'bar' / 1 /
         P0 'bar' / 1 /
         R  'J por mol K' / 8.314 / ;
* ══════════════════════════════ FIN DE DATOS ══════════════════════════════════════

Set sv 'solves' / NLP, CNS / ;
Parameters
   b(e)         'moles de atomos en la carga'
   gRT(i)       'dG entre RT, con phi y P'
   nNLP(pp,i)   'moles al terminar el NLP'
   nK(pp,i)     'moles en el equilibrio'
   yK(pp,i)     'fraccion mol en el equilibrio'
   nTK(pp)      'moles totales'
   lamK(pp,e)   'lambda entre RT'
   balK(pp,e)   'balance de atomos, entra - sale'
   kktK(pp)     'condiciones de Lagrange, max abs(residuo)'
   difK(pp)     'NLP contra CNS, max abs(dn)'
   pctDob(pp)   'porcentaje del carbono alimentado en especies con C=C'
   pctCic(pp)   'porcentaje del carbono alimentado en ciclicas'
   dnu(rx)      'cambio en moles de gas de la reaccion'
   dGrx(rx)     'dG de reaccion, J por mol'
   Kt(rx)       'K = exp(-dGrx/RT)'
   Kc(pp,rx)    'producto de (y P/P0)^nu'
   atomRx(rx,e) 'atomos que no cierran en la reaccion (debe ser 0)'
   estado(pp,sv) 'model status'
   bien(pp,sv)   '1 si el solve salio bien' ;
b(e)       = sum(i, A(e,i)*n0(i));
dnu(rx)    = sum(i, nu(rx,i));
dGrx(rx)   = sum(i, nu(rx,i)*dGf(i));
Kt(rx)     = exp(-dGrx(rx)/(R*T));
atomRx(rx,e) = sum(i, A(e,i)*nu(rx,i));
abort$(smax((rx,e), abs(atomRx(rx,e))) > 0) 'Una reaccion no conserva los atomos', atomRx;

* IPOPT sin texto en la terminal ni errores de evaluacion en el .lst
$onEcho > ipopt.opt
print_level 0
sb yes
print_eval_error no
$offEcho

Variables  lnn(i), lnNt, z, lam(e) ;
Equations  balance(e), total, objetivo, potencial(i) ;
balance(e)..    sum(i, A(e,i)*exp(lnn(i))) =e= b(e);
total..         sum(i, exp(lnn(i)))        =e= exp(lnNt);
objetivo..      z =e= sum(i, exp(lnn(i))*(gRT(i) + lnn(i) - lnNt));
potencial(i)..  gRT(i) + lnn(i) - lnNt + sum(e, A(e,i)*lam(e)) =e= 0;

lnn.lo(i) = -700;

Model gibbs / balance, total, objetivo / ;
Model kkt   / balance, total, potencial / ;
option nlp = ipopt, cns = ipopt, limrow = 0, limcol = 0, solprint = silent;
gibbs.optfile = 1;  kkt.optfile = 1;

loop(pp,
   P = pp.val;
   gRT(i) = dGf(i)/(R*T) + log(phi(i)) + log(P/P0);
   lnn.l(i) = log(sum(e, b(e))/(3*card(i)));
   lnNt.l   = log(sum(i, exp(lnn.l(i))));
   solve gibbs using nlp minimizing z;
   estado(pp,'NLP') = gibbs.modelstat;
   bien(pp,'NLP')   = (gibbs.modelstat <= 2 and gibbs.solvestat = 1);
   nNLP(pp,i) = exp(lnn.l(i));
   lam.l(e) = -balance.m(e);
   solve kkt using cns;
   estado(pp,'CNS') = kkt.modelstat;
   bien(pp,'CNS')   = (kkt.modelstat >= 15 and kkt.modelstat <= 17 and kkt.solvestat = 1);
   nK(pp,i)   = exp(lnn.l(i));
   yK(pp,i)   = exp(lnn.l(i) - lnNt.l);
   nTK(pp)    = exp(lnNt.l);
   lamK(pp,e) = lam.l(e);
   balK(pp,e) = b(e) - sum(i, A(e,i)*nK(pp,i));
   kktK(pp)   = smax(i, abs(gRT(i) + lnn.l(i) - lnNt.l + sum(e, A(e,i)*lam.l(e))));
   difK(pp)   = smax(i, abs(nNLP(pp,i) - nK(pp,i)));
   pctDob(pp) = 100*sum(dobl(i), A('C',i)*nK(pp,i))/b('C');
   pctCic(pp) = 100*sum(cicl(i), A('C',i)*nK(pp,i))/b('C');
   Kc(pp,rx)  = exp(sum(i, nu(rx,i)*(lnn.l(i) - lnNt.l + log(P/P0))));
);

Scalars  Pa 'presion baja, bar', Pb 'presion alta, bar', H2a, H2b, nTa, nTb ;
Pa  = smin(pp, pp.val);                  Pb  = smax(pp, pp.val);
H2a = sum(pp$(pp.val = Pa), nK(pp,'H2'));  H2b = sum(pp$(pp.val = Pb), nK(pp,'H2'));
nTa = sum(pp$(pp.val = Pa), nTK(pp));      nTb = sum(pp$(pp.val = Pb), nTK(pp));

option nK:6:1:1, yK:6:1:1, lamK:6:1:1, pctDob:4, pctCic:4;
display nK, yK, lamK, pctDob, pctCic, estado;

$ifThen set salida
file fcsv / '%salida%' /;
fcsv.nr = 2; fcsv.nd = 12; fcsv.pw = 32767; fcsv.nz = 0;
put fcsv 'P_bar,especie,n_mol,y' /;
loop((pp,i), put pp.tl:0 ',' i.tl:0 ',' nK(pp,i):22:14 ',' yK(pp,i):22:14 /);
putclose fcsv;
$endIf

* ------------------------------ REPORTE LIMPIO -----------------------------------
* Mismos titulos que p3_pentanos_gibbs.py. Se guarda junto a este archivo y se copia
* a la terminal. Solo si este es el archivo que se corre (no en la revision
* automatica de la extension de VS Code).
$ifThen "%system.incParent%" == ""
Scalars  nTot 'solves corridos', nBien 'solves que salieron bien', primero ;
nTot = card(pp)*card(sv);  nBien = sum((pp,sv), bien(pp,sv));

file frep / '%system.fp%%system.fn%_resultados.txt' /;
frep.pw = 255;  frep.nz = 0;
put frep;
put / '====================================================================================================' /
      'PROBLEMA 3 — Pentanos en equilibrio a ' T:0:0 ' K, P = ' Pa:0:0 ' y ' Pb:0:0
      ' bar: multiplicadores de Lagrange   [GAMS, IPOPT]' /
      '====================================================================================================' /
      'Datos de la maestra: ΔG° a ' T:0:0 ' K (J/mol). R = ' R:0:3 ' J/(mol·K), RT = ' (R*T):0:1
      ' J/mol, P° = ' P0:0:0 ' bar. Gas ideal.' /
      'especie                 C   H   ΔG° (J/mol)     ΔG°/RT  n0 (mol)   grupo' /;
loop(i,
   put i.te(i):<22 A('C',i):3:0 A('H',i):4:0 dGf(i):14:2 (dGf(i)/(R*T)):11:6 n0(i):10:2;
   if(grp(i), put '   ' grp.te(i););
   put /;
);

put / '====================================================================================================' /
      'a) Balances atómicos de la alimentación' /
      '====================================================================================================' /;
loop(e,
   put 'b_' e.tl:0 ' = ';
   primero = 1;
   loop(i$n0(i), if(not primero, put ' + ';);  put A(e,i):0:0 '·' n0(i):0:1;  primero = 0;);
   put ' = ' b(e):0:4 ' mol de átomos de ' e.tl:0 /;
);
put 'Balances Σ a_ik·n_i = b_k:' /;
loop(e,
   put '  ' e.tl:0 ': ';
   primero = 1;
   loop(i$A(e,i), if(not primero, put ' + ';);  put A(e,i):0:0 '·n(' i.te(i) ')';  primero = 0;);
   put ' = ' b(e):0:0 /;
);

put / '====================================================================================================' /
      'a) Equilibrio por multiplicadores de Lagrange: moles y fracciones mol' /
      '====================================================================================================' /
      'Para cada especie i:  ΔG°_i/RT + ln(y_i·P/P°) + (C_i·λ_C + H_i·λ_H)/RT = 0,  y_i = n_i/Σn' /
      'más los dos balances: 9 ecuaciones, 9 incógnitas (ln n_i, λ_C/RT, λ_H/RT).' /
      'NLP (min G) y después CNS con las condiciones de Lagrange, en ln n_i, desde el reparto uniforme '
      'n_i = Σb/(3·N) = ' (sum(e, b(e))/(3*card(i))):0:6 ' mol.' /;
loop(pp,
   put / 'P = ' pp.tl:0 ' bar' /
         'especie                 n0 (mol)       n (mol)           y' /;
   loop(i, put i.te(i):<22 n0(i):10:2 nK(pp,i):14:6 yK(pp,i):12:6 /);
   put 'total                 ' sum(i, n0(i)):10:2 nTK(pp):14:6 sum(i, yK(pp,i)):12:6 /;
   loop(e, put 'λ_' e.tl:0 ' = ' (lamK(pp,e)*R*T):14:3 ' J/mol   (λ_' e.tl:0 '/RT = ' lamK(pp,e):0:6 ')' /);
);

put / '====================================================================================================' /
      'b) Carbono alimentado en hidrocarburos con C=C y en moléculas cíclicas' /
      '====================================================================================================' /
      '% del carbono alimentado = 100·Σ(5·n_i)/b_C, con b_C = ' b('C'):0:0 ' mol' /
      'Con al menos un C=C: ';
primero = 1;
loop(dobl(i), if(not primero, put ', ';);  put i.te(i);  primero = 0;);
put / 'Cíclicas:            ';
primero = 1;
loop(cicl(i), if(not primero, put ', ';);  put i.te(i);  primero = 0;);
put / '(';
primero = 1;
loop(i$(dobl(i) and cicl(i)), if(not primero, put ' y ';);  put i.te(i);  primero = 0;);
put ' cuentan en los dos grupos: son cíclicas y tienen C=C.)' /
    'P (bar)    % C en C=C   % C en cíclicas' /;
loop(pp, put pp.tl:<9 pctDob(pp):12:4 pctCic(pp):18:4 /);

put / '====================================================================================================' /
      'c) Producción de H2 al subir la presión y Le Chatelier' /
      '====================================================================================================' /
      'Reacciones independientes desde n-pentano y su Δν = Σν_i (cambio en moles de gas):' /;
loop(rx,
   put '  ' rx.tl:0 ': ' rx.te(rx):<48 ' Δν = ';
   if(dnu(rx) > 0, put '+';);
   put dnu(rx):0:0 /;
);
put 'P (bar)      H2 (mol)   n total (mol)        y_H2' /;
loop(pp, put pp.tl:<9 nK(pp,'H2'):12:6 nTK(pp):16:6 yK(pp,'H2'):12:6 /);
put 'Cambio de ' Pa:0:0 ' a ' Pb:0:0 ' bar: ΔH2 = ';
if(H2b - H2a >= 0, put '+';);
put (H2b - H2a):0:6 ' mol (';
if(H2b - H2a >= 0, put '+';);
put (100*(H2b - H2a)/H2a):0:2 ' %), Δn total = ';
if(nTb - nTa >= 0, put '+';);
put (nTb - nTa):0:6 ' mol' /;
if(H2b < H2a,
   put 'Al subir la presión de ' Pa:0:0 ' a ' Pb:0:0 ' bar se produce menos H2 (' H2a:0:4 ' → ' H2b:0:4 ' mol).' /
       'Sí es consistente con Le Chatelier: las deshidrogenaciones (R2 a R5) tienen Δν > 0,' /
       'aumentan los moles de gas, así que al subir P el equilibrio se desplaza hacia menos' /
       'moles (hacia los pentanos). La isomerización R1 tiene Δν = 0: isopentano/n-pentano = '
       sum(pp$(pp.val = Pa), nK(pp,'iC5')/nK(pp,'nC5')):0:4 ' y '
       sum(pp$(pp.val = Pb), nK(pp,'iC5')/nK(pp,'nC5')):0:4 ' a ' Pa:0:0 ' y ' Pb:0:0 ' bar.' /;
else
   put 'Al subir la presión de ' Pa:0:0 ' a ' Pb:0:0 ' bar el H2 NO baja (' H2a:0:4 ' → ' H2b:0:4
       ' mol): NO es lo que predice Le Chatelier. REVISAR.' /;
);

put / '====================================================================================================' /
      'Comprobación y estado de los solves' /
      '====================================================================================================' /
      'P (bar)   balance C (mol)   balance H (mol)   Lagrange máx |residuo|   NLP contra CNS máx |Δn| (mol)' /;
loop(pp,
   put pp.tl:<9;
   frep.nr = 2;
   put balK(pp,'C'):16:1 balK(pp,'H'):18:1 kktK(pp):25:1 difK(pp):32:1 /;
   frep.nr = 1;
);
put 'K = exp(−ΔG°rxn/RT) contra Π(y_i·P/P°)^ν:' /
    'P (bar)   reacción   ΔG°rxn (J/mol)               K   Π(y_i·P/P°)^ν   error rel.' /;
loop((pp,rx),
   put pp.tl:<10 rx.tl:<9 dGrx(rx):16:2;
   frep.nr = 2;
   put Kt(rx):16:6 Kc(pp,rx):16:6 abs(Kc(pp,rx)/Kt(rx) - 1):13:1 /;
   frep.nr = 1;
);
put 'Estado: ' nBien:0:0 ' de ' nTot:0:0 ' solves salieron bien.' /;
loop((pp,sv)$(not bien(pp,sv)),
   put '  No salió bien: ' sv.tl:0 ', P = ' pp.tl:0 ' bar (model status ' estado(pp,sv):0:0 ').' /;
);
putclose frep;
execute 'cat "%system.fp%%system.fn%_resultados.txt"';
$endIf
