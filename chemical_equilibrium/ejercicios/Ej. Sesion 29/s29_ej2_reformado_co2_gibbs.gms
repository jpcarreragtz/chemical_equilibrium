$offListing
$offSymXRef offSymList
$title Reformado de CH4 con H2O y CO2 por minimizacion de Gibbs - Sesion 29, Ejercicio 2 (1000 K; 1 y 100 bar)
* =================================================================================
* Copiado de plantilla/plantilla_gibbs.gms. Par de s29_ej2_reformado_co2_gibbs.py.
* Ejecutar:  gams s29_ej2_reformado_co2_gibbs.gms        (solo la tabla: agrega lo=0)
*   Ruta completa si gams no esta en el PATH:
*   /Library/Frameworks/GAMS.framework/Versions/Current/Resources/gams s29_ej2_reformado_co2_gibbs.gms
* Resultados: en la terminal y en s29_ej2_reformado_co2_gibbs_resultados.txt.
* Sistema: una fase gaseosa con CH4, CO2, CO, H2O, H2 y N2 (inerte) a 1000 K.
*   Alimentacion: 1 CH4, 1 H2O, 0.50 N2 y CO2 = 0.5, 1 y 2 mol; P = 1 y 100 bar (6 casos).
* SUPUESTO (pendiente de confirmar con la maestra): solucion ideal de gases
*   (Lewis-Randall). phi_i es el de la especie pura a (T, P) por la virial generalizada
*   de Pitzer, calculado aqui mismo, y entra en G como ln(y_i*phi_i*P/P0), igual que
*   en S27. Cada caso se resuelve tambien con phi = 1 para comparar.
* METODO (CLAUDE.md): variable ln(n_i) (sin limite en 0), NLP que minimiza nG/RT y
*   luego CNS con las condiciones de Lagrange. Solver IPOPT, callado.
* Datos: dGf a 1000 K de data/janaf_dgf.json (NIST-JANAF); Tc, Pc y omega de
*   data/criticas_b1.json (Tabla B.1 de SVA).
* =================================================================================

* ═════════════════════════════ DATOS (edita aqui) ═════════════════════════════════
Sets
   i  'especies (el texto es la fuente de dGf)'
      / CH4 'JANAF C-067', CO2 'JANAF C-095', CO 'JANAF C-093', H2O 'JANAF H-064',
        H2 'JANAF referencia', N2 'JANAF N-023' /
   e  'elementos'  / C, H, O, N /
   k  'casos'      / 1*6 /
   pp 'presiones en bar' / 1, 100 /
   kp(k,pp) 'presion de cada caso' / (1,2,3).1, (4,5,6).100 /
   f  'modelo de phi' / Pitzer, uno / ;

Parameters
   dGf(i)  'J por mol a 1000 K (NIST-JANAF, data/janaf_dgf.json)'
      / CH4 19492, CO2 -395886, CO -200275, H2O -192590, H2 0, N2 0 /
   n0fijo(i) 'alimentacion fija en mol' / CH4 1, H2O 1, N2 0.50 /
   co2(k)  'mol de CO2 alimentado' / 1 0.5, 2 1, 3 2, 4 0.5, 5 1, 6 2 /
   Tc(i)   'K (Tabla B.1 de SVA)'
      / CH4 190.6, CO2 304.2, CO 132.9, H2O 647.1, H2 33.19, N2 126.2 /
   Pc(i)   'bar (Tabla B.1 de SVA)'
      / CH4 45.99, CO2 73.83, CO 34.99, H2O 220.55, H2 13.13, N2 34.0 /
   omega(i) 'factor acentrico (Tabla B.1 de SVA)'
      / CH4 0.012, CO2 0.224, CO 0.048, H2O 0.345, H2 -0.216, N2 0.038 / ;

Table A(e,i) 'atomos del elemento e por molecula de i'
        CH4  CO2  CO  H2O  H2  N2
   C     1    1    1   0    0   0
   H     4    0    0   2    2   0
   O     0    2    1   1    0   0
   N     0    0    0   0    0   2 ;

Scalars  T  'K'   / 1000 /
         P  'bar' / 1 /
         P0 'bar' / 1 /
         R  'J por mol K' / 8.314 / ;
* ══════════════════════════════ FIN DE DATOS ══════════════════════════════════════

* phi de especie pura por Pitzer (misma formula que core.nonideal.phi_pitzer)
Parameters
   Tr(i), Prd(pp,i), B0(i), B1(i), Zp(pp,i), Vr(pp,i), phiP(pp,i) ;
Tr(i)      = T/Tc(i);
Prd(pp,i)  = pp.val/Pc(i);
B0(i)      = 0.083 - 0.422/Tr(i)**1.6;
B1(i)      = 0.139 - 0.172/Tr(i)**4.2;
phiP(pp,i) = exp((Prd(pp,i)/Tr(i))*(B0(i) + omega(i)*B1(i)));
Zp(pp,i)   = 1 + (B0(i) + omega(i)*B1(i))*Prd(pp,i)/Tr(i);
Vr(pp,i)   = Zp(pp,i)*Tr(i)/Prd(pp,i);

Set sv 'solves' / NLP, CNS / ;
Parameters
   n0(i)        'alimentacion del caso, mol'
   phi(i)       'coeficiente de fugacidad del caso'
   b(e)         'moles de atomos en la carga'
   gRT(i)       'dGf entre RT, con phi y P'
   nK(k,f,i)    'moles en el equilibrio'
   yK(k,f,i)    'fraccion mol en el equilibrio'
   nTK(k,f)     'moles totales'
   lamK(k,f,e)  'lambda entre RT'
   XK(k,f)      'conversion de CH4'
   H2CH4(k,f)   'mol de H2 por mol de CH4 alimentado'
   H2CO(k,f)    'relacion H2 a CO'
   balK(k,f)    'balance de atomos, max abs(entra - sale)'
   kktK(k,f)    'condiciones de Lagrange, max abs(residuo)'
   estado(k,f,sv) 'model status'
   bien(k,f,sv)   '1 si el solve salio bien' ;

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

loop((k,f),
   P = sum(kp(k,pp), pp.val);
   n0(i) = n0fijo(i);  n0('CO2') = co2(k);
   phi(i) = 1;
   phi(i)$sameas(f,'Pitzer') = sum(kp(k,pp), phiP(pp,i));
   b(e)   = sum(i, A(e,i)*n0(i));
   gRT(i) = dGf(i)/(R*T) + log(phi(i)) + log(P/P0);
   lnn.l(i) = log(sum(e, b(e))/(3*card(i)));
   lnNt.l   = log(sum(i, exp(lnn.l(i))));
   solve gibbs using nlp minimizing z;
   estado(k,f,'NLP') = gibbs.modelstat;
   bien(k,f,'NLP')   = (gibbs.modelstat <= 2 and gibbs.solvestat = 1);
   lam.l(e) = -balance.m(e);
   solve kkt using cns;
   estado(k,f,'CNS') = kkt.modelstat;
   bien(k,f,'CNS')   = (kkt.modelstat >= 15 and kkt.modelstat <= 17 and kkt.solvestat = 1);
   nK(k,f,i)   = exp(lnn.l(i));
   yK(k,f,i)   = exp(lnn.l(i) - lnNt.l);
   nTK(k,f)    = exp(lnNt.l);
   lamK(k,f,e) = lam.l(e);
   XK(k,f)     = (n0('CH4') - nK(k,f,'CH4'))/n0('CH4');
   H2CH4(k,f)  = nK(k,f,'H2')/n0('CH4');
   H2CO(k,f)   = nK(k,f,'H2')/nK(k,f,'CO');
   balK(k,f)   = smax(e, abs(sum(i, A(e,i)*nK(k,f,i)) - b(e)));
   kktK(k,f)   = smax(i, abs(gRT(i) + lnn.l(i) - lnNt.l + sum(e, A(e,i)*lam.l(e))));
);

option XK:5:1:1, H2CH4:5:1:1, H2CO:5:1:1, phiP:5:1:1;
display phiP, XK, H2CH4, H2CO, estado;

* ------------------------------ REPORTE LIMPIO -----------------------------------
* Mismos titulos que s29_ej2_reformado_co2_gibbs.py. Se guarda junto a este archivo y
* se copia a la terminal. Solo si este es el archivo que se corre (no en la revision
* automatica de la extension de VS Code).
$ifThen "%system.incParent%" == ""
Scalars  nTot 'solves corridos', nBien 'solves que salieron bien' ;
nTot = card(k)*card(f)*card(sv);  nBien = sum((k,f,sv), bien(k,f,sv));

file frep / '%system.fp%%system.fn%_resultados.txt' /;
frep.pw = 200;  frep.nz = 0;
put frep;
put / '====================================================================================================' /
      'Datos: ΔG°f a ' T:0:0 ' K (J/mol)   [GAMS, IPOPT]' /
      '====================================================================================================' /;
loop(i, put i.tl:<6 dGf(i):10:0 '   ' i.te(i) /);

put / '====================================================================================================' /
      '1. Coeficientes de fugacidad φ_i de especie pura (Pitzer) a ' T:0:0 ' K' /
      '====================================================================================================' /
      'SUPUESTO (pendiente de confirmar con la maestra): solución ideal de gases (Lewis-Randall): '
      'φ_i de la especie pura a (T, P) por Pitzer, dentro de ln(y_i·φ_i·P/P°).' /
      'ln φ = (Pr/Tr)·(B0 + ω·B1), B0 = 0.083 − 0.422/Tr^1.6, B1 = 0.139 − 0.172/Tr^4.2;' /
      'Z = 1 + (B0 + ω·B1)·Pr/Tr, Vr = Z·Tr/Pr; la correlación es válida si Vr ≥ 2.' /;
loop(pp,
   put / 'P = ' pp.tl:0 ' bar' /
         'especie    Tc (K)  Pc (bar)       ω       Tr       Pr        B0        B1        Z        Vr  Vr ≥ 2       φ_i' /;
   loop(i,
      put i.tl:<8 Tc(i):9:2 Pc(i):10:2 omega(i):8:3 Tr(i):9:4 Prd(pp,i):9:4 B0(i):10:5 B1(i):10:5
          Zp(pp,i):9:5 Vr(pp,i):10:3;
      if(Vr(pp,i) >= 2,  put '      sí';  else  put '      NO';);
      put phiP(pp,i):10:5 /;
   );
);

put / '====================================================================================================' /
      '2. Equilibrio por caso: CH4 ' n0fijo('CH4'):0:0 ', H2O ' n0fijo('H2O'):0:0 ', N2 ' n0fijo('N2'):0:2
      ' y CO2 variable (mol), a ' T:0:0 ' K' /
      '====================================================================================================' /;
loop(k,
   put / 'Caso ' k.tl:0 ': CO2 = ';
   if(frac(co2(k)) = 0,  put co2(k):0:0;  else  put co2(k):0:1;);
   put ' mol, P = ' sum(kp(k,pp), pp.val):0:0 ' bar' /
       'especie   n0 (mol)    n_i (mol)         y_i       φ_i   n_i (φ = 1)  y_i (φ = 1)' /;
   loop(i,
      put i.tl:<8 (n0fijo(i) + co2(k)$sameas(i,'CO2')):10:2 nK(k,'Pitzer',i):13:6 yK(k,'Pitzer',i):12:6
          sum(kp(k,pp), phiP(pp,i)):10:5 nK(k,'uno',i):14:6 yK(k,'uno',i):13:6 /;
   );
   put 'total   ' (sum(i, n0fijo(i)) + co2(k)):10:2 nTK(k,'Pitzer'):13:6 sum(i, yK(k,'Pitzer',i)):12:6
       '':10 nTK(k,'uno'):14:6 sum(i, yK(k,'uno',i)):13:6 /
       'conversión de CH4           = ' XK(k,'Pitzer'):0:6 '   (φ = 1: ' XK(k,'uno'):0:6 ')' /
       'mol H2 / mol CH4 alimentado = ' H2CH4(k,'Pitzer'):0:6 '   (φ = 1: ' H2CH4(k,'uno'):0:6 ')' /
       'H2/CO                       = ' H2CO(k,'Pitzer'):0:6 '   (φ = 1: ' H2CO(k,'uno'):0:6 ')' /;
);

put / '====================================================================================================' /
      '3. Resumen de los 6 casos' /
      '====================================================================================================' /
      'CO2 (mol)  P (bar)        φ     X_CH4  H2/CH4 alim.     H2/CO    n total' /;
loop((k,f),
   if(frac(co2(k)) = 0,  put co2(k):9:0;  else  put co2(k):9:1;);
   put sum(kp(k,pp), pp.val):9:0;
   if(sameas(f,'Pitzer'),  put '   Pitzer';  else  put '        1';);
   put XK(k,f):10:5 H2CH4(k,f):14:5 H2CO(k,f):10:5 nTK(k,f):11:5 /;
);

put / '====================================================================================================' /
      '4. Comprobación y estado de los solves' /
      '====================================================================================================' /;
frep.nr = 2;
put 'Balance de átomos, máx |entra − sale| en los 12 escenarios =' smax((k,f), balK(k,f)):0:2 ' mol' /
    'Condiciones de Lagrange, máx |residuo| en los 12 escenarios =' smax((k,f), kktK(k,f)):0:2 /;
frep.nr = 1;
put 'Estado: ' nBien:0:0 ' de ' nTot:0:0 ' solves salieron bien.' /;
loop((k,f,sv)$(not bien(k,f,sv)),
   put '  No salió bien: ' sv.tl:0 ', caso ' k.tl:0 ', φ ' f.tl:0 ' (model status ' estado(k,f,sv):0:0 ').' /;
);
putclose frep;
execute 'cat "%system.fp%%system.fn%_resultados.txt"';
$endIf
