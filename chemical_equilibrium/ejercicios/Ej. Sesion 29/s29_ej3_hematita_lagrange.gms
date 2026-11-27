$offListing
$offSymXRef offSymList
$title Reduccion de hematita con H2 - multiplicadores de Lagrange con solidos puros - Sesion 29, Ejercicio 3 (1000 K, 1 bar)
* =================================================================================
* Copiado de plantilla/plantilla_gibbs.gms. Par de s29_ej3_hematita_lagrange.py.
* Ejecutar:  gams s29_ej3_hematita_lagrange.gms        (solo la tabla: agrega lo=0)
*   Ruta completa si gams no esta en el PATH:
*   /Library/Frameworks/GAMS.framework/Versions/Current/Resources/gams s29_ej3_hematita_lagrange.gms
* Resultados: en la terminal y en s29_ej3_hematita_lagrange_resultados.txt.
* Sistema: gas ideal H2 + H2O; solidos puros candidatos Fe, FeO, Fe3O4 y Fe2O3.
*   A) 1 Fe2O3 + 10 H2;  B) 1 Fe2O3 + 12 H2 + 0.50 H2O;  C) 1 Fe2O3 + 6 H2 + 0.50 H2O
* Por cada caso:
*   (i)  CNS con las ecuaciones de Lagrange y los balances suponiendo Fe + FeO.
*        n_Fe y n_FeO son variables libres, para que se vea el n negativo del caso C.
*   (ii) NLP que minimiza G con los 4 solidos como variables positivas y el gas en
*        ln n: encuentra el conjunto real de solidos. Despues, CNS con las ecuaciones
*        de Lagrange de ese conjunto (regla del proyecto: NLP y luego CNS), que deja
*        lambda y los moles sin el margen de las cotas del NLP.
*   D_s = dGf_s + suma de a_sj por lambda_j: D > 0 ausencia estable, D < 0 aparece,
*   D = 0 coexistencia.
* Variable: ln(n_i) del gas, sin limite inferior en 0. Solver IPOPT, callado.
* Datos: dGf a 1000 K de data/janaf_dgf.json (NIST-JANAF). FeO es FeO(cr), tabla
*   Fe-018, como en clase; no la wustita Fe0.947O (Fe-001). R = 8.314 J/(mol K).
* =================================================================================

* ═════════════════════════════ DATOS (edita aqui) ═════════════════════════════════
Sets
   g  'gas (el texto es la fuente de dGf)' / H2 'JANAF referencia', H2O 'JANAF H-064' /
   s  'solidos puros candidatos (el texto es la fuente de dGf)'
      / Fe 'JANAF Fe-003', FeO 'JANAF Fe-018', Fe3O4 'JANAF Fe-032', Fe2O3 'JANAF Fe-030' /
   e  'elementos' / Fe, O, H /
   c  'casos (el texto es la alimentacion)'
      / A '1 Fe2O3 + 10 H2', B '1 Fe2O3 + 12 H2 + 0.50 H2O', C '1 Fe2O3 + 6 H2 + 0.50 H2O' /
   sup(s) 'solidos del supuesto, como en clase' / Fe, FeO / ;

Parameters
   dGg(g)  'J por mol a 1000 K (NIST-JANAF)' / H2 0, H2O -192590 /
   dGs(s)  'J por mol a 1000 K (NIST-JANAF)' / Fe 0, FeO -206955, Fe3O4 -792602, Fe2O3 -561866 / ;

Table Ag(e,g) 'atomos del elemento e por molecula del gas g'
        H2  H2O
   Fe    0   0
   O     0   1
   H     2   2 ;

Table As(e,s) 'atomos del elemento e por formula del solido s'
        Fe  FeO  Fe3O4  Fe2O3
   Fe    1   1     3      2
   O     0   1     4      3
   H     0   0     0      0 ;

Table n0g(c,g) 'gas alimentado, mol'
        H2   H2O
   A    10   0
   B    12   0.50
   C     6   0.50 ;

Table n0s(c,s) 'solidos alimentados, mol'
        Fe2O3
   A     1
   B     1
   C     1 ;

Scalars  T  'K'   / 1000 /
         P  'bar' / 1 /
         P0 'bar' / 1 /
         R  'J por mol K' / 8.314 / ;
* ══════════════════════════════ FIN DE DATOS ══════════════════════════════════════

Set sv 'solves de cada caso' / CNS_supuesto, NLP, CNS_real / ;
Set act(s) 'solidos que entran en el modelo que se resuelve' ;
Scalars  RT 'J por mol', primero 'auxiliar del reporte' ;
RT = R*T;
Parameters
   b(e)          'moles de atomos en la carga del caso'
   bC(c,e)       'moles de atomos en la carga'
   gRT(g)        'dGf entre RT, gas'
   gsRT(s)       'dGf entre RT, solidos'
* (i) supuesto Fe + FeO
   lamS(c,e)     'lambda entre RT del supuesto'
   yS(c,g)       'fraccion mol del supuesto'
   nGasS(c,g)       'moles de gas del supuesto'
   nSolS(c,s)      'moles de solidos del supuesto (libres)'
   DS(c,s)       'D_s con los lambda del supuesto, J por mol'
   factS(c)      '1 si el supuesto es factible (todo n >= 0)'
* (ii) conjunto real
   presC(c,s)    'solidos presentes segun el NLP'
   nGasN(c,g)       'moles de gas del NLP'
   nSolN(c,s)      'moles de solidos del NLP'
   zN(c)         'G entre RT del NLP'
   lamR(c,e)     'lambda entre RT final'
   yR(c,g)       'fraccion mol final'
   nGasR(c,g)       'moles de gas finales'
   nSolR(c,s)      'moles de solidos finales'
   DR(c,s)       'D_s final, J por mol'
   MR(c)         'metalizacion, por ciento'
   zR(c)         'G entre RT final'
   balR(c)       'balance de atomos, max abs(entra - sale)'
   kktR(c)       'ecuaciones de Lagrange, max abs(residuo)'
   estado(c,sv)  'model status'
   bien(c,sv)    '1 si el solve salio bien' ;
gRT(g)  = dGg(g)/RT;
gsRT(s) = dGs(s)/RT;
bC(c,e) = sum(g, Ag(e,g)*n0g(c,g)) + sum(s, As(e,s)*n0s(c,s));

* IPOPT sin texto en la terminal ni errores de evaluacion en el .lst
$onEcho > ipopt.opt
print_level 0
sb yes
print_eval_error no
$offEcho

Variables  lnn(g), lnNt, z, lam(e), ns(s) ;
Equations  balance(e), total, objetivo, potencial(g), solido(s) ;
balance(e)..       sum(g, Ag(e,g)*exp(lnn(g))) + sum(act(s), As(e,s)*ns(s)) =e= b(e);
total..            sum(g, exp(lnn(g))) =e= exp(lnNt);
objetivo..         z =e= sum(g, exp(lnn(g))*(gRT(g) + lnn(g) - lnNt + log(P/P0)))
                         + sum(act(s), gsRT(s)*ns(s));
potencial(g)..     gRT(g) + lnn(g) - lnNt + log(P/P0) + sum(e, Ag(e,g)*lam(e)) =e= 0;
solido(s)$act(s).. gsRT(s) + sum(e, As(e,s)*lam(e)) =e= 0;

lnn.lo(g) = -700;

Model gibbs    'minimiza G con los solidos de act'              / balance, total, objetivo / ;
Model lagrange 'ecuaciones de Lagrange con los solidos de act'  / balance, total, potencial, solido / ;
option nlp = ipopt, cns = ipopt, limrow = 0, limcol = 0, solprint = silent;
gibbs.optfile = 1;  lagrange.optfile = 1;

loop(c,
   b(e) = bC(c,e);
*  (i) Supuesto Fe + FeO: CNS con n_Fe y n_FeO libres
   act(s) = sup(s);
   ns.lo(s) = -inf;  ns.l(s) = 0.5;
   lnn.l(g) = log(b('H')/4);  lnNt.l = log(b('H')/2);  lam.l(e) = 0;
   solve lagrange using cns;
   estado(c,'CNS_supuesto') = lagrange.modelstat;
   bien(c,'CNS_supuesto')   = (lagrange.modelstat >= 15 and lagrange.modelstat <= 17 and lagrange.solvestat = 1);
   lamS(c,e) = lam.l(e);
   yS(c,g)   = exp(lnn.l(g) - lnNt.l);
   nGasS(c,g)   = exp(lnn.l(g));
   nSolS(c,s)  = ns.l(s)$sup(s);
   DS(c,s)   = (gsRT(s) + sum(e, As(e,s)*lam.l(e)))*RT;
   factS(c)  = (smin(sup, ns.l(sup)) >= -1e-9);
*  (ii) Conjunto real: NLP con los 4 solidos como variables positivas
   act(s) = yes;
   ns.lo(s) = 0;  ns.l(s) = 0.5;
   lnn.l(g) = log(b('H')/4);  lnNt.l = log(b('H')/2);
   solve gibbs using nlp minimizing z;
   estado(c,'NLP') = gibbs.modelstat;
   bien(c,'NLP')   = (gibbs.modelstat <= 2 and gibbs.solvestat = 1);
   presC(c,s) = (ns.l(s) > 1e-6);
   nGasN(c,g)    = exp(lnn.l(g));
   nSolN(c,s)   = ns.l(s);
   zN(c)      = z.l;
   lam.l(e)   = -balance.m(e);
*  y CNS con las ecuaciones de Lagrange del conjunto que encontro el NLP
   act(s) = yes$presC(c,s);
   ns.lo(s) = -inf;
   solve lagrange using cns;
   estado(c,'CNS_real') = lagrange.modelstat;
   bien(c,'CNS_real')   = (lagrange.modelstat >= 15 and lagrange.modelstat <= 17 and lagrange.solvestat = 1);
   lamR(c,e) = lam.l(e);
   yR(c,g)   = exp(lnn.l(g) - lnNt.l);
   nGasR(c,g)   = exp(lnn.l(g));
   nSolR(c,s)  = ns.l(s)$presC(c,s);
   DR(c,s)   = (gsRT(s) + sum(e, As(e,s)*lam.l(e)))*RT;
   MR(c)     = 100*nSolR(c,'Fe')/b('Fe');
   zR(c)     = sum(g, nGasR(c,g)*(gRT(g) + log(yR(c,g)*P/P0))) + sum(s, gsRT(s)*nSolR(c,s));
   balR(c)   = smax(e, abs(sum(g, Ag(e,g)*nGasR(c,g)) + sum(s, As(e,s)*nSolR(c,s)) - b(e)));
   kktR(c)   = max(smax(g, abs(gRT(g) + log(yR(c,g)*P/P0) + sum(e, Ag(e,g)*lam.l(e)))),
                   smax(s$presC(c,s), abs(gsRT(s) + sum(e, As(e,s)*lam.l(e)))));
);

option nSolS:6:1:1, nSolR:6:1:1, DR:3:1:1, lamR:6:1:1;
display nSolS, nSolR, lamR, DR, estado;

* ------------------------------ REPORTE LIMPIO -----------------------------------
* Mismos titulos que s29_ej3_hematita_lagrange.py. Se guarda junto a este archivo y se
* copia a la terminal. Solo si este es el archivo que se corre (no en la revision
* automatica de la extension de VS Code).
$ifThen "%system.incParent%" == ""
Scalars  nTot 'solves corridos', nBien 'solves que salieron bien' ;
nTot = card(c)*card(sv);  nBien = sum((c,sv), bien(c,sv));

file frep / '%system.fp%%system.fn%_resultados.txt' /;
frep.pw = 250;  frep.nz = 0;
put frep;
put / '================================================================================================' /
      'Datos: ΔG°f a ' T:0:0 ' K (J/mol), P = ' P:0:0 ' bar   [GAMS, IPOPT]' /
      '================================================================================================' /;
loop(g, put g.tl:<10 dGg(g):10:0 '   ' g.te(g) /);
loop(s, put s.tl:0 '(s)' @11 dGs(s):10:0 '   ' s.te(s) /);
put 'R = ' R:0:3 ' J/(mol·K), RT = ' RT:0:1 ' J/mol. FeO(s) es FeO(cr), Fe-018; no la wustita Fe0.947O (Fe-001).' /
    'Casos: ';
primero = 1;
loop(c, if(not primero, put '; ';);  put c.tl:0 ') ' c.te(c);  primero = 0;);
put /;

put / '================================================================================================' /
      '1. Supuesto Fe + FeO: ecuaciones de Lagrange   (CNS)' /
      '================================================================================================' /
      '  H2 : ln y_H2 + 2·λ_H/RT = 0' /
      '  H2O: ΔG°_H2O/RT + ln y_H2O + 2·λ_H/RT + λ_O/RT = 0' /
      '  FeO: ΔG°_FeO + λ_Fe + λ_O = 0' /
      '  Fe : λ_Fe = 0' /
      '  y_H2 + y_H2O = 1' /
      'Con dos sólidos, λ y y_i no dependen de la alimentación: son los mismos en A, B y C.' /
      '                 J/mol        λ/RT' /;
loop(e, put 'λ_' e.tl:<6 (0 + round(lamS('A',e)*RT, 3)):14:3 (0 + round(lamS('A',e), 6)):12:6 /);
put 'y_H2O/y_H2 = exp[−(ΔG°_H2O + λ_O)/RT] = ' (yS('A','H2O')/yS('A','H2')):0:6 /
    'y_H2 = ' yS('A','H2'):0:6 ', y_H2O = ' yS('A','H2O'):0:6 /
    'Diferencia máxima de λ/RT entre los tres casos:';
frep.nr = 2;
put smax((c,e), abs(lamS(c,e) - lamS('A',e))):0:1 /;
frep.nr = 1;

put / '================================================================================================' /
      '2. Supuesto Fe + FeO: moles con los balances de H, O y Fe, factibilidad y metalización' /
      '================================================================================================' /
      'H: 2·n_H2 + 2·n_H2O = b_H;  O: n_H2O + n_FeO = b_O;  Fe: n_Fe + n_FeO = b_Fe' /
      'M = 100·n_Fe / b_Fe (b_Fe = mol de átomos de Fe alimentados)' /
      'caso     b_H   b_O  b_Fe       n_H2     n_H2O     n_FeO      n_Fe    M (%)   factibilidad (todo n ≥ 0)' /;
loop(c,
   put c.tl:<6;
   if(frac(bC(c,'H')) = 0,   put bC(c,'H'):6:0;   else  put bC(c,'H'):6:1;);
   if(frac(bC(c,'O')) = 0,   put bC(c,'O'):6:0;   else  put bC(c,'O'):6:1;);
   if(frac(bC(c,'Fe')) = 0,  put bC(c,'Fe'):6:0;  else  put bC(c,'Fe'):6:1;);
   put nGasS(c,'H2'):11:6 nGasS(c,'H2O'):10:6 nSolS(c,'FeO'):10:6 nSolS(c,'Fe'):10:6;
   if(factS(c),
      put (100*nSolS(c,'Fe')/bC(c,'Fe')):9:3 '   factible' /;
   elseif nSolS(c,'Fe') < 0,
      put '        —   NO factible: n_Fe = ' nSolS(c,'Fe'):0:4 ' < 0' /;
   else
      put '        —   NO factible: n_FeO = ' nSolS(c,'FeO'):0:4 ' < 0' /;
   );
);

put / '================================================================================================' /
      '3. D_s = ΔG°_s + Σ a_sj·λ_j con los λ del supuesto Fe + FeO (J/mol)' /
      '================================================================================================' /
      'Lectura de la diapositiva: D > 0 ausencia estable, D < 0 aparece, D = 0 coexistencia.' /;
put 'hematita  Fe2O3  D = ' dGs('Fe2O3'):0:0 ' + ' As('Fe','Fe2O3'):0:0 '·λ_Fe + ' As('O','Fe2O3'):0:0
    '·λ_O = ' DS('A','Fe2O3'):9:3;
if(DS('A','Fe2O3') > 1e-6,       put '   D > 0: ausencia estable' /;
elseif DS('A','Fe2O3') < -1e-6,  put '   D < 0: aparece' /;
else                             put '   D = 0: coexistencia' /;
);
put 'magnetita Fe3O4  D = ' dGs('Fe3O4'):0:0 ' + ' As('Fe','Fe3O4'):0:0 '·λ_Fe + ' As('O','Fe3O4'):0:0
    '·λ_O = ' DS('A','Fe3O4'):9:3;
if(DS('A','Fe3O4') > 1e-6,       put '   D > 0: ausencia estable' /;
elseif DS('A','Fe3O4') < -1e-6,  put '   D < 0: aparece' /;
else                             put '   D = 0: coexistencia' /;
);
put 'Son los mismos en A, B y C, porque solo dependen de los λ.' /;

put / '================================================================================================' /
      '4. Conjunto real de sólidos: NLP que minimiza G con los 4 sólidos ≥ 0, y CNS de Lagrange con ese conjunto' /
      '================================================================================================' /;
loop(c,
   put / 'Caso ' c.tl:0 ': ' c.te(c) /;
   if(factS(c) and smin(s$(not sup(s)), DS(c,s)) >= -1e-6,
      put 'El supuesto Fe + FeO es factible (todo n ≥ 0) y D ≥ 0 en hematita y magnetita: es el equilibrio.' /;
   elseif nSolS(c,'Fe') < 0,
      put 'El supuesto Fe + FeO NO es factible: n_Fe = ' nSolS(c,'Fe'):0:4 ' < 0. Se busca el conjunto real.' /;
   else
      put 'El supuesto Fe + FeO NO es el equilibrio. Se busca el conjunto real.' /;
   );
*  los solidos que el NLP deja en su cota (0) se muestran como salen, en notacion E
   put 'NLP (mol): n_H2 = ' nGasN(c,'H2'):0:6 ', n_H2O = ' nGasN(c,'H2O'):0:6;
   loop(s,
      put ', n_' s.tl:0 ' =';
      if(presC(c,s),  put ' ' nSolN(c,s):0:6;
      else            frep.nr = 2;  put nSolN(c,s):9:1;  frep.nr = 1;
      );
   );
   put /;
   put 'Conjunto real: ';
   primero = 1;
   loop(s$presC(c,s), if(not primero, put ' + ';);  put s.tl:0;  primero = 0;);
   put '. Equilibrio completo:' / '  ';
   primero = 1;
   loop(e,
      if(not primero, put ',  ';);
      put 'λ_' e.tl:0 ' = ' (0 + round(lamR(c,e)*RT, 3)):0:3 ' J/mol (λ/RT = ' (0 + round(lamR(c,e), 6)):0:6 ')';
      primero = 0;
   );
   put / '  gas:     n_H2 = ' nGasR(c,'H2'):0:6 ' mol (y = ' yR(c,'H2'):0:6 '),  n_H2O = ' nGasR(c,'H2O'):0:6
         ' mol (y = ' yR(c,'H2O'):0:6 ')' /
         '  sólidos: ';
   primero = 1;
   loop(s, if(not primero, put ',  ';);  put 'n_' s.tl:0 ' = ' nSolR(c,s):0:6;  primero = 0;);
   put ' mol' /
       '  metalización M = 100·' nSolR(c,'Fe'):0:6 '/' bC(c,'Fe'):0:0 ' = ' MR(c):0:3 ' %' /
       '  D_s (J/mol): ';
   primero = 1;
   loop(s,
      if(not primero, put ';  ';);
      put s.tl:0 ' ';
      if(presC(c,s),           put '0.000 (presente)';
      elseif DR(c,s) > 1e-6,   put DR(c,s):0:3 ' (D > 0: ausencia estable)';
      elseif DR(c,s) < -1e-6,  put DR(c,s):0:3 ' (D < 0: aparece)';
      else                     put DR(c,s):0:3 ' (D = 0: coexistencia)';
      );
      primero = 0;
   );
   put /;
);

put / '================================================================================================' /
      '5. Comprobación: NLP contra CNS, balance de átomos y residuos de Lagrange' /
      '================================================================================================' /
      'caso    G/RT (NLP)      G/RT (CNS)   máx |Δn| NLP−CNS   balance máx |entra − sale|   Lagrange máx |residuo|   mín D ausentes (J/mol)' /;
loop(c,
   put c.tl:<4 zN(c):14:9 zR(c):16:9;
   frep.nr = 2;
   put max(smax(g, abs(nGasN(c,g) - nGasR(c,g))), smax(s, abs(nSolN(c,s) - nSolR(c,s)))):19:1
       balR(c):29:1 kktR(c):25:1;
   frep.nr = 1;
   put smin(s$(not presC(c,s)), DR(c,s)):25:3 /;
);

put / '================================================================================================' /
      '6. Resumen' /
      '================================================================================================' /
      'caso  alimentación                sólidos           y_H2     y_H2O      n_Fe     n_FeO   n_Fe3O4   n_Fe2O3    M (%)' /;
loop(c,
   put c.tl:<6 c.te(c):<28;
   primero = 1;
   loop(s$presC(c,s), if(not primero, put ' + ';);  put s.tl:0;  primero = 0;);
   put @47 yR(c,'H2'):10:6 yR(c,'H2O'):10:6;
   loop(s, put nSolR(c,s):10:6;);
   put MR(c):9:3 /;
);

put / 'Estado: ' nBien:0:0 ' de ' nTot:0:0 ' solves salieron bien.' /;
loop((c,sv)$(not bien(c,sv)),
   put '  No salió bien: ' sv.tl:0 ', caso ' c.tl:0 ' (model status ' estado(c,sv):0:0 ').' /;
);
putclose frep;
execute 'cat "%system.fp%%system.fn%_resultados.txt"';
$endIf
