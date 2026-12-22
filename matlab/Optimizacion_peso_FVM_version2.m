%% ========================================================================
% OPTIMIZACION DEL PESO DEL DISIPADOR CON FVM - NVIDIA RTX 5090
% Trabajo Final 30.48 - Transferencia de Calor (ITBA) - Punto 2
%
% Parte del Punto 1 (V2/Eleccion_disipador_Teertstra.m): mismos datos de la
% GPU, presupuesto termico, propiedades del aire, catalogo Boyd y modelo
% de conveccion de Teertstra, Yovanovich, Culham y Lemczyk (1999).
%
% MODELO FVM (conjugado, cuasi-3D):
%  - Celda de repeticion = 1 canal: una aleta completa (2 caras) + la franja
%    de base de ancho p = tf + s + el aire de un canal. N-1 celdas en
%    paralelo por disipador (igual que Teertstra: N-1 canales activos).
%  - Solido: conduccion 2D en (x = flujo, y = altura) por volumenes finitos.
%    Base con profundidad p, aleta con profundidad tf. Se desprecia el
%    gradiente en el espesor de la aleta (Bi << 0.1, verificado).
%  - Aire: balance de energia 1D en x (temperatura de mezcla), acoplado a
%    cada volumen de aleta: C*(Ta_i - Ta_i-1) = sum h*A*(Ts - Ta_medio).
%  - h: coeficiente de Teertstra re-referido a la temperatura de mezcla
%    local (h_bulk_ideal_eq de V2): h_b = C*NTU/Af, NTU = -ln(1-eps_ideal).
%    Es un h uniforme equivalente, NO un h local de entrada.
%  - Base inferior isoterma (condensador de la camara de vapor, Rvapor~0).
%    Se informa tambien la cota con flujo uniforme (sin camara de vapor).
%  - Punta, cantos y base expuesta adiabaticos (igual que Teertstra/V2).
%  - Se elimina la dimension lateral z porque la camara de vapor reparte el
%    calor uniformemente sobre todo el ancho: todas las celdas son iguales.
%
% OPTIMIZACION: min masa(N, Hf, tb) s.a. T_GPU <= 90 C y dominio de
% validez de Teertstra (Re_D, Re*, s/Hf, Bi). El perfil extruido fija tf y
% s (paso). Se mecaniza: altura de aleta Hf, espesor de base tb y numero de
% aletas N (se retiran aletas de los bordes). L = L_corte fijo (layout V2).
% Busqueda exhaustiva: para cada (tb, Hf) se resuelve el FVM de la celda y
% se obtiene el N minimo que cumple R_disip <= R_req (R_celda no depende
% de N: h de Teertstra depende solo de s, L y u).
% ========================================================================
clear; clc; close all;

%% 1. DATOS (identicos a V2)
q_total = 575; T_gpu_max = 85; T_amb = 35; A_die = 750e-6;
n_disip = 2; q_cu = q_total/n_disip;
t_TIM = 0.05e-3; k_TIM = 73; R_TIM = t_TIM/(k_TIM*A_die);
A_cond = 25000e-6; t_wall = 0.4e-3; k_cu = 386; t_wick = 0.3e-3; k_wick = 40;
R_VC = t_wall/(k_cu*A_die) + t_wick/(k_wick*A_die) + ...
    t_wick/(k_wick*A_cond) + t_wall/(k_cu*A_cond);
H_max_mm = 80; W_max_mm = 137; L_corte = 105e-3;
u_vec = [3 4 5 6 7]; u_diseno = 6;
% Criterio de velocidad para optimizar:
%  'u_min_catalogo': el disipador optimizado debe funcionar en TODO el rango
%     de velocidades en que funciona el de catalogo seleccionado en V2. Se
%     calcula su velocidad minima u_min (T_GPU = 90 C) y se optimiza a esa
%     velocidad; como R decrece con u, cumple para toda u >= u_min.
%  'u_fija': se optimiza a u_diseno (la u_min puede subir).
criterio_u = 'u_min_catalogo';
perfil_a_optimizar = "Boyd_83250";   % disipador elegido ("" = el que selecciona V2 a u_diseno)
u_bajo = 1;                % [m/s] cota inferior para buscar u_min
barrido_u_diseno = true;   % repite seleccion V2 -> u_min -> optimo para cada u de u_vec

% EVALUACION MANUAL: evalua una geometria elegida a mano, sin optimizar.
% tf y s salen del perfil del catalogo; N, Hf, tb, L y u se eligen aca.
evaluar_manual = false;
manual = struct('perfil',"Boyd_83245",'N',41,'Hf_mm',21.80,'tb_mm',3.05, ...
    'L_mm',105,'u_ms',6);
aire = struct('k',0.0289,'nu',19.30e-6,'Pr',0.700,'rho',1.049,'cp',1008);
Re_star_min = 0.1; Re_star_max = 100; Re_D_lim = 2300;
aspecto_max = 0.20; Bi_max = 0.1;

%% 2. PARAMETROS DE LA OPTIMIZACION
% Temperatura de DISENO de la GPU. T_gpu_max = 90 C es el limite de la
% especificacion (throttling); se disena por debajo para dejar margen.
T_gpu_diseno = 85;    % [C] igual al limite, coherente con la seleccion de V2
assert(T_gpu_diseno<=T_gpu_max,'T_gpu_diseno no puede superar T_gpu_max.');
margen_GPU_C = T_gpu_max-T_gpu_diseno;   % [C] margen respecto de 90 C
u_alto = 15;          % [m/s] cota superior para buscar u_min
tb_min_mm = 3.05;     % [mm] base mas delgada del catalogo usado (Boyd 74535)
paso_Hf_mm = 0.1;     % [mm] resolucion de la altura de aleta
paso_tb_mm = 0.25;    % [mm] resolucion del espesor de base
malla_busq = struct('nx',30,'nyb',4,'nyf',20);   % malla de busqueda
malla_fina = struct('nx',80,'nyb',12,'nyf',60);  % malla de verificacion
mallas_conv = [15 2 10; 30 4 20; 60 8 40; 80 12 60; 120 16 90];
estudio_u = true;                 % optimo para cada u de u_vec
estudio_L = true;                 % sensibilidad al largo de corte
L_estudio_mm = [50 60 70 80 90 100 105];
estudio_tb = true;                % sensibilidad al espesor minimo de base
tb_min_estudio_mm = [2 2.5 3.05 4 5 6.15];
% En los estudios de sensibilidad tb se limita a {tb_min, tb_catalogo}:
% el barrido completo de la corrida nominal muestra que el optimo es tb_min.

R_total_max = (T_gpu_diseno-T_amb)/q_total;
R_req = n_disip*(R_total_max-R_TIM-R_VC);   % R_disip maxima por disipador
assert(R_req>0,'No queda presupuesto termico para el disipador.');

P = struct('aire',aire,'R_req',R_req,'Re_star_min',Re_star_min, ...
    'Re_star_max',Re_star_max,'Re_D_lim',Re_D_lim,'aspecto_max',aspecto_max, ...
    'Bi_max',Bi_max,'tb_min',tb_min_mm*1e-3,'paso_Hf',paso_Hf_mm*1e-3, ...
    'paso_tb',paso_tb_mm*1e-3,'malla',malla_busq,'tb_completo',true, ...
    'q_total',q_total,'q_cu',q_cu,'T_amb',T_amb,'R_TIM',R_TIM,'R_VC',R_VC);

fprintf('=== PRESUPUESTO TERMICO ===\n');
fprintf('T_GPU de diseno = %.1f C (limite %.0f C, margen %.1f C)\n',T_gpu_diseno,T_gpu_max,margen_GPU_C);
fprintf('R_TIM = %.6f | R_VC = %.6f | R_disip_req c/u = %.6f C/W\n\n',R_TIM,R_VC,R_req);

%% 3. CATALOGO
carpeta_script = fileparts(mfilename('fullpath'));
if isempty(carpeta_script), carpeta_script = pwd; end
archivo_csv = fullfile(carpeta_script,'catalogo_boyd.csv');
assert(isfile(archivo_csv),'Coloca catalogo_boyd.csv junto al archivo .m.');
catalogo = readtable(archivo_csv,'TextType','string');
n_perf = height(catalogo);
geo = cell(n_perf,1);
for i = 1:n_perf
    g.Modelo = catalogo.Modelo(i);
    g.W0 = catalogo.W_mm(i)*1e-3; g.H0 = catalogo.H_mm(i)*1e-3;
    g.tb0 = catalogo.t_base_mm(i)*1e-3; g.tf = catalogo.t_aleta_mm(i)*1e-3;
    g.N0 = catalogo.N_aletas(i); g.k = catalogo.k_W_mK(i); g.rho = catalogo.rho_kg_m3(i);
    g.Hf0 = g.H0-g.tb0; g.s = (g.W0-g.N0*g.tf)/(g.N0-1);
    g.OK = g.Hf0>0 && g.s>0 && catalogo.H_mm(i)<=H_max_mm && catalogo.W_mm(i)<=W_max_mm;
    g.masa0_g = masa_g(g,g.N0,g.Hf0,g.tb0,L_corte);
    geo{i} = g;
end

%% 4. VALIDACION DEL FVM CONTRA EL MODELO GLOBAL DE V2 (u_diseno)
fprintf('=== VALIDACION FVM vs. V2 (geometria de catalogo, u = %.1f m/s) ===\n',u_diseno);
val = table('Size',[n_perf 6],'VariableTypes',{'string','double','double','double','double','string'}, ...
    'VariableNames',{'Modelo','R_V2_CW','R_FVM_busq_CW','R_FVM_fina_CW','dif_pct','estado'});
for i = 1:n_perf
    g = geo{i}; val.Modelo(i) = g.Modelo;
    if ~g.OK
        val{i,2:5} = nan(1,4); val.estado(i) = "GEOMETRIA_INVALIDA"; continue;
    end
    [okd,mot] = dominio(g,g.Hf0,L_corte,u_diseno,P);
    if ~okd
        val{i,2:5} = nan(1,4); val.estado(i) = "FUERA_DOMINIO: "+mot; continue;
    end
    val.R_V2_CW(i) = R_V2(g,u_diseno,L_corte,aire);
    o1 = fvm_celda(g.s,g.tf,g.tb0,g.Hf0,L_corte,u_diseno,g.k,aire,malla_busq,'T');
    o2 = fvm_celda(g.s,g.tf,g.tb0,g.Hf0,L_corte,u_diseno,g.k,aire,malla_fina,'T');
    val.R_FVM_busq_CW(i) = o1.R/(g.N0-1); val.R_FVM_fina_CW(i) = o2.R/(g.N0-1);
    val.dif_pct(i) = 100*(val.R_FVM_fina_CW(i)/val.R_V2_CW(i)-1);
    val.estado(i) = sprintf("OK (balance %.1e)",o2.err_balance);
end
disp(val);

%% 4b. VERIFICACION DEL FVM CONTRA LA SOLUCION ANALITICA DE ALETA
% Con el aire fijo a T_in y la base inferior isoterma, el problema es 1D
% en y y tiene solucion exacta: pared plana (base, profundidad p) en serie
% con una aleta de punta adiabatica (Incropera/Holman):
%   R = tb/(k p L) + 1/(sqrt(h P k Ac)*tanh(m Hf)),  P = 2L, Ac = tf L,
%   m = sqrt(2h/(k tf))  (cantos de la aleta adiabaticos, como en el FVM).
% Verifica la discretizacion de la conduccion; el acople con el aire ya
% se verifica con el balance de energia y la comparacion con V2.
% Se verifica con el disipador que se optimiza (perfil_a_optimizar); si no
% esta fijado, con el primer perfil valido del catalogo.
iv = [];
if strlength(perfil_a_optimizar)>0, iv = find(catalogo.Modelo==perfil_a_optimizar,1); end
if isempty(iv), iv = find(~isnan(val.R_FVM_fina_CW),1); end
assert(~isempty(iv),'No hay perfiles validos para la verificacion.');
gv = geo{iv}; tv = teertstra_h(gv.s,L_corte,u_diseno,aire);
m_v = sqrt(2*tv.h_b/(gv.k*gv.tf));
R_anal = gv.tb0/(gv.k*(gv.tf+gv.s)*L_corte) + ...
    1/(sqrt(tv.h_b*2*L_corte*gv.k*gv.tf*L_corte)*tanh(m_v*gv.Hf0));
nm = size(mallas_conv,1); R_verif = zeros(nm,1);
for m = 1:nm
    M = struct('nx',mallas_conv(m,1),'nyb',mallas_conv(m,2),'nyf',mallas_conv(m,3));
    o = fvm_celda(gv.s,gv.tf,gv.tb0,gv.Hf0,L_corte,u_diseno,gv.k,aire,M,'T',true);
    R_verif(m) = o.R;
end
err_verif = 100*abs(R_verif/R_anal-1);
n_vol = mallas_conv(:,1).*(mallas_conv(:,2)+mallas_conv(:,3));
verif = table(mallas_conv(:,1),mallas_conv(:,2),mallas_conv(:,3),n_vol,R_verif, ...
    repmat(R_anal,nm,1),err_verif,'VariableNames', ...
    {'nx','nyb','nyf','n_vol','R_celda_FVM_CW','R_celda_analitica_CW','error_pct'});
orden = log(err_verif(1:end-1)./err_verif(2:end))./log(mallas_conv(2:end,1)./mallas_conv(1:end-1,1));
fprintf('\n=== VERIFICACION ANALITICA (%s, aire fijo) ===\n',char(gv.Modelo));
disp(verif);
fprintf('Orden de convergencia observado: %s (esperado ~2)\n\n',mat2str(round(orden',2)));

%% 4c. DISIPADOR SELECCIONADO (V2) Y SU VELOCIDAD MINIMA
% Seleccion igual a V2: el mas liviano de catalogo que cumple a u_diseno.
masa_ok = inf(n_perf,1);
for i = 1:n_perf
    if ~isnan(val.R_V2_CW(i)) && val.R_V2_CW(i) <= R_req, masa_ok(i) = geo{i}.masa0_g; end
end
if strlength(perfil_a_optimizar)>0
    i_sel = find(catalogo.Modelo==perfil_a_optimizar,1);
    assert(~isempty(i_sel),'perfil_a_optimizar no esta en el catalogo.');
else
    assert(any(isfinite(masa_ok)),'Ningun perfil de catalogo cumple a u_diseno (V2).');
    [~,i_sel] = min(masa_ok);
end
gs = geo{i_sel};
fR_cat = @(u) R_celda(gs.s,gs.tf,gs.tb0,gs.Hf0,L_corte,u,gs.k,aire,malla_fina)/(gs.N0-1);
u_min_cat = u_minima(fR_cat,R_req,u_bajo,u_alto);
u_min_cat_V2 = u_minima(@(u) R_V2(gs,u,L_corte,aire),R_req,u_bajo,u_alto);
fprintf('=== DISIPADOR A OPTIMIZAR: %s (catalogo, %.1f g) ===\n',char(gs.Modelo),gs.masa0_g);
fprintf('Velocidad minima de funcionamiento (T_GPU = %.0f C): FVM %.3f m/s | V2 %.3f m/s\n', ...
    T_gpu_diseno,u_min_cat,u_min_cat_V2);
switch criterio_u
    case 'u_min_catalogo', u_opt = u_min_cat;
    case 'u_fija', u_opt = u_diseno;
    otherwise, error('criterio_u debe ser ''u_min_catalogo'' o ''u_fija''.');
end
assert(isfinite(u_opt),'El disipador de catalogo no cumple en el rango de u buscado.');
fprintf('Se optimiza a u = %.3f m/s (criterio %s)\n\n',u_opt,criterio_u);

%% 4d. EVALUACION MANUAL DE UNA GEOMETRIA
if evaluar_manual
    im = find(catalogo.Modelo==manual.perfil,1);
    assert(~isempty(im),'manual.perfil no esta en el catalogo.');
    gm = geo{im}; Lm = manual.L_mm*1e-3; um_ = manual.u_ms;
    Nm = manual.N; Hfm = manual.Hf_mm*1e-3; tbm = manual.tb_mm*1e-3;
    assert(Nm>=2 && Nm<=gm.N0 && Nm==round(Nm),'N debe ser entero entre 2 y N del catalogo.');
    assert(Hfm>0 && Hfm<=gm.Hf0+1e-12,'Hf no puede superar la del catalogo.');
    assert(tbm>0 && tbm<=gm.tb0+1e-12,'tb no puede superar la del catalogo.');
    [okm,motm] = dominio(gm,Hfm,Lm,um_,P);
    em = evaluar(gm,Nm,Hfm,tbm,Lm,um_,P,malla_fina);
    fRm = @(u) R_celda(gm.s,gm.tf,tbm,Hfm,Lm,u,gm.k,aire,malla_fina)/(Nm-1);
    umin_m = u_minima(fRm,R_req,u_bajo,max(u_alto,um_));
    fprintf('=== EVALUACION MANUAL: %s | N = %d | Hf = %.2f mm | tb = %.2f mm | L = %.0f mm | u = %.2f m/s ===\n', ...
        char(gm.Modelo),Nm,Hfm*1e3,tbm*1e3,Lm*1e3,um_);
    if okm, fprintf('Dominio de Teertstra: OK\n');
    else, fprintf('ATENCION, fuera del dominio de Teertstra: %s\n',motm); end
    fprintf('Masa = %.1f g (catalogo %.1f g) | W = %.2f mm | R_disip = %.5f C/W (max %.5f)\n', ...
        em.Masa_g,gm.masa0_g,em.W_mm,em.R_disip,R_req);
    fprintf('T_GPU = %.2f C | T_base = %.2f C | T_aire_salida = %.2f C | u_min = %.3f m/s\n', ...
        em.T_GPU_C,em.T_base_C,em.T_aire_salida_C,umin_m);
    fprintf('Re_D = %.0f | Re* = %.2f | s/Hf = %.3f | Bi = %.2e | CFM = %.2f | dP = %.1f Pa\n', ...
        em.Re_D,em.Re_star,em.s_Hf,em.Bi,em.CFM,em.dP_fric_Pa);
    if em.R_disip <= R_req, fprintf('-> CUMPLE T_GPU <= %.0f C\n\n',T_gpu_diseno);
    else, fprintf('-> NO CUMPLE T_GPU <= %.0f C\n\n',T_gpu_diseno); end
end

%% 5. OPTIMIZACION NOMINAL (u_opt, L_corte, barrido completo de tb)
fprintf('=== OPTIMIZACION DE PESO (u = %.3f m/s, L = %.0f mm) ===\n',u_opt,L_corte*1e3);
opt = cell(n_perf,1);
tic;
for i = 1:n_perf
    if ~geo{i}.OK, opt{i} = struct('ok',false,'motivo',"GEOMETRIA",'hist',[]); continue; end
    opt{i} = optimizar_perfil(geo{i},u_opt,L_corte,P);
end
fprintf('Tiempo de busqueda: %.1f s\n',toc);
tab_opt = tabla_optimos(geo,opt,u_opt,L_corte);
disp(tab_opt);
assert(any(tab_opt.OK),'Ningun perfil admite un diseno que cumpla 90 C.');
if strcmp(criterio_u,'u_min_catalogo')
    iw = i_sel;                          % se optimiza el disipador elegido en V2
    assert(opt{iw}.ok,'El disipador seleccionado no admite un diseno optimizado.');
    fprintf('(La tabla muestra todos los perfiles como referencia; se optimiza %s)\n',char(gs.Modelo));
else
    [~,iw] = min(tab_opt.Masa_opt_g);
end
gw = geo{iw}; ow = opt{iw};

%% 6. VERIFICACION DEL GANADOR CON MALLA FINA
% Si la malla fina diera R > R_req (diferencia de malla), se sube Hf.
Hf_w = ow.Hf; N_w = ow.N; tb_w = ow.tb;
fin = evaluar(gw,N_w,Hf_w,tb_w,L_corte,u_opt,P,malla_fina);
while fin.R_disip > R_req && Hf_w+P.paso_Hf <= gw.Hf0+1e-12
    Hf_w = Hf_w+P.paso_Hf; fin = evaluar(gw,N_w,Hf_w,tb_w,L_corte,u_opt,P,malla_fina);
end
orig = evaluar(gw,gw.N0,gw.Hf0,gw.tb0,L_corte,u_opt,P,malla_fina);
solo_base = evaluar(gw,gw.N0,gw.Hf0,min(P.tb_min,gw.tb0),L_corte,u_opt,P,malla_fina);
comp = struct2table([orig; solo_base; fin]);
comp = addvars(comp,["Catalogo";"Solo base mecanizada";"Optimo FVM"],'Before',1,'NewVariableNames','Variante');
var_geo = [gw.N0 gw.Hf0 gw.tb0; gw.N0 gw.Hf0 min(P.tb_min,gw.tb0); N_w Hf_w tb_w];
u_min_var = zeros(3,1);
for v = 1:3
    fRv = @(u) R_celda(gw.s,gw.tf,var_geo(v,3),var_geo(v,2),L_corte,u,gw.k,aire,malla_fina)/(var_geo(v,1)-1);
    u_min_var(v) = u_minima(fRv,R_req,u_bajo,u_alto);
end
comp.u_min_ms = u_min_var;
% Curva fuera de diseno: T_GPU vs u del catalogo y del optimo
u_curva = linspace(min(u_vec),max([u_vec, ceil(max(u_min_var))+1]),21);
TG_curva = zeros(2,numel(u_curva));
for v = 1:2
    vv = [1 3]; gv_ = var_geo(vv(v),:);
    for j = 1:numel(u_curva)
        Rj = R_celda(gw.s,gw.tf,gv_(3),gv_(2),L_corte,u_curva(j),gw.k,aire,malla_fina)/(gv_(1)-1);
        TG_curva(v,j) = T_amb+q_total*(R_TIM+R_VC)+q_cu*Rj;
    end
end
fprintf('\n=== GANADOR: %s ===\n',char(gw.Modelo));
disp(comp(:,{'Variante','N','Hf_mm','tb_mm','W_mm','Masa_g','R_disip_CW','T_GPU_C', ...
    'u_min_ms','T_base_C','T_aire_salida_C','R_flujo_unif_max_CW','CFM','dP_fric_Pa'}));
fprintf('Velocidad minima: catalogo %.3f m/s -> optimo %.3f m/s\n',u_min_var(1),u_min_var(3));
fprintf('Reduccion de masa: %.1f g -> %.1f g por disipador (%.1f %%), %.1f g el par\n', ...
    orig.Masa_g,fin.Masa_g,100*(1-fin.Masa_g/orig.Masa_g),2*fin.Masa_g);
fprintf('Calor por cuartos de altura de aleta (base -> punta): %s\n', ...
    mat2str(round(fin.frac_cuartos,3)));

% Convergencia de malla del optimo
R_conv = zeros(size(mallas_conv,1),1);
for m = 1:size(mallas_conv,1)
    M = struct('nx',mallas_conv(m,1),'nyb',mallas_conv(m,2),'nyf',mallas_conv(m,3));
    o = fvm_celda(gw.s,gw.tf,tb_w,Hf_w,L_corte,u_opt,gw.k,aire,M,'T');
    R_conv(m) = o.R/(N_w-1);
end
n_vol = mallas_conv(:,1).*(mallas_conv(:,2)+mallas_conv(:,3));
fprintf('Convergencia de malla: '); fprintf('%d vol: %.6f | ',[n_vol R_conv]'); fprintf('\n');

%% 7. ESTUDIOS DE SENSIBILIDAD (u y L)
Ps = P; Ps.tb_completo = false;
sens_u = table(); sens_L = table();
if estudio_u
    for j = 1:numel(u_vec)
        o_u = cell(n_perf,1);
        for i = 1:n_perf
            if geo{i}.OK, o_u{i} = optimizar_perfil(geo{i},u_vec(j),L_corte,Ps);
            else, o_u{i} = struct('ok',false,'motivo',"GEOMETRIA",'hist',[]); end
        end
        sens_u = [sens_u; tabla_optimos(geo,o_u,u_vec(j),L_corte)]; %#ok<AGROW>
    end
    fprintf('\n=== OPTIMO POR VELOCIDAD (L = %.0f mm) ===\n',L_corte*1e3);
    for j = 1:numel(u_vec)
        t = sens_u(sens_u.u_ms==u_vec(j) & sens_u.OK,:);
        if isempty(t), fprintf('u = %.1f m/s: ningun diseno cumple.\n',u_vec(j));
        else, [~,k] = min(t.Masa_opt_g);
            fprintf('u = %.1f m/s: %s | %.1f g | N = %d | Hf = %.2f mm | tb = %.2f mm\n', ...
                u_vec(j),char(t.Modelo(k)),t.Masa_opt_g(k),t.N_opt(k),t.Hf_opt_mm(k),t.tb_opt_mm(k));
        end
    end
end
if estudio_L
    for j = 1:numel(L_estudio_mm)
        o_L = cell(n_perf,1);
        for i = 1:n_perf
            if geo{i}.OK, o_L{i} = optimizar_perfil(geo{i},u_opt,L_estudio_mm(j)*1e-3,Ps);
            else, o_L{i} = struct('ok',false,'motivo',"GEOMETRIA",'hist',[]); end
        end
        sens_L = [sens_L; tabla_optimos(geo,o_L,u_opt,L_estudio_mm(j)*1e-3)]; %#ok<AGROW>
    end
    fprintf('\n=== SENSIBILIDAD AL LARGO DE CORTE (u = %.2f m/s) ===\n',u_opt);
    fprintf('(R_VC se mantiene como en V2; no se recalcula A_cond)\n');
    for j = 1:numel(L_estudio_mm)
        t = sens_L(abs(sens_L.L_mm-L_estudio_mm(j))<1e-9 & sens_L.OK,:);
        if isempty(t), fprintf('L = %3.0f mm: ningun diseno cumple.\n',L_estudio_mm(j));
        else, [~,k] = min(t.Masa_opt_g);
            fprintf('L = %3.0f mm: %s | %.1f g | N = %d | Hf = %.2f mm\n', ...
                L_estudio_mm(j),char(t.Modelo(k)),t.Masa_opt_g(k),t.N_opt(k),t.Hf_opt_mm(k));
        end
    end
end

sens_tb = table();
if estudio_tb
    for j = 1:numel(tb_min_estudio_mm)
        Pt = Ps; Pt.tb_min = tb_min_estudio_mm(j)*1e-3;
        o_t = cell(n_perf,1);
        for i = 1:n_perf
            if geo{i}.OK, o_t{i} = optimizar_perfil(geo{i},u_opt,L_corte,Pt);
            else, o_t{i} = struct('ok',false,'motivo',"GEOMETRIA",'hist',[]); end
        end
        t = tabla_optimos(geo,o_t,u_opt,L_corte);
        t.tb_min_mm = repmat(tb_min_estudio_mm(j),n_perf,1);
        sens_tb = [sens_tb; t]; %#ok<AGROW>
    end
    fprintf('\n=== SENSIBILIDAD AL ESPESOR MINIMO DE BASE (u = %.2f m/s) ===\n',u_opt);
    fprintf('(valores bajo 3.05 mm son extrapolacion: no hay perfiles asi en el catalogo)\n');
    for j = 1:numel(tb_min_estudio_mm)
        t = sens_tb(sens_tb.tb_min_mm==tb_min_estudio_mm(j) & sens_tb.OK,:);
        if isempty(t), fprintf('tb_min = %.2f mm: ningun diseno cumple.\n',tb_min_estudio_mm(j));
        else, [~,k] = min(t.Masa_opt_g);
            fprintf('tb_min = %.2f mm: %s | %.1f g | N = %d | Hf = %.2f mm | tb = %.2f mm\n', ...
                tb_min_estudio_mm(j),char(t.Modelo(k)),t.Masa_opt_g(k),t.N_opt(k), ...
                t.Hf_opt_mm(k),t.tb_opt_mm(k));
        end
    end
end

%% 7b. BARRIDO DE u_diseno: seleccion V2 -> u_min -> optimo, para cada u
% u_diseno solo influye en QUE disipador elige V2. La u_min es propia de
% ese disipador, asi que para cada u de u_vec se repite el proceso y se
% chequea que el optimo cumpla 90 C en u_min y en todas las u >= u_min.
bar_u = table();
if barrido_u_diseno
    cache = containers.Map('KeyType','char','ValueType','any');
    for j = 1:numel(u_vec)
        uj = u_vec(j);
        mk = inf(n_perf,1);
        for i = 1:n_perf
            g = geo{i}; if ~g.OK, continue; end
            if dominio(g,g.Hf0,L_corte,uj,P) && R_V2(g,uj,L_corte,aire) <= R_req
                mk(i) = g.masa0_g;
            end
        end
        fila = fila_barrido(uj,"NINGUNO",NaN(1,9),false);
        if any(isfinite(mk))
            [~,ij] = min(mk); g = geo{ij}; clave = char(g.Modelo);
            if isKey(cache,clave)
                fila = cache(clave); fila.u_diseno_ms = uj;
            else
                fR = @(u) R_celda(g.s,g.tf,g.tb0,g.Hf0,L_corte,u,g.k,aire,malla_fina)/(g.N0-1);
                um = u_minima(fR,R_req,u_bajo,u_alto);
                fila = fila_barrido(uj,g.Modelo,[g.masa0_g um NaN(1,7)],false);
                if isfinite(um), o = optimizar_perfil(g,um,L_corte,P); else, o.ok = false; end
                if o.ok
                    Hf_j = o.Hf;   % verificacion con malla fina
                    while R_celda(g.s,g.tf,o.tb,Hf_j,L_corte,um,g.k,aire,malla_fina)/(o.N-1) > R_req ...
                            && Hf_j+P.paso_Hf <= g.Hf0+1e-12
                        Hf_j = Hf_j+P.paso_Hf;
                    end
                    fRo = @(u) R_celda(g.s,g.tf,o.tb,Hf_j,L_corte,u,g.k,aire,malla_fina)/(o.N-1);
                    umo = u_minima(fRo,R_req,u_bajo,u_alto);
                    TGmax = -inf;                  % chequeo en u_min y en toda u >= u_min
                    for uk = [um, u_vec(u_vec>=um)]
                        TGmax = max(TGmax,T_amb+q_total*(R_TIM+R_VC)+q_cu*fRo(uk));
                    end
                    mo = masa_g(g,o.N,Hf_j,o.tb,L_corte);
                    ok_j = umo <= um+1e-6 && TGmax <= T_gpu_diseno+1e-6;
                    fila = fila_barrido(uj,g.Modelo,[g.masa0_g um o.N Hf_j*1e3 o.tb*1e3 mo umo ...
                        100*(1-mo/g.masa0_g) TGmax],ok_j);
                end
                cache(clave) = fila;
            end
        end
        bar_u = [bar_u; struct2table(fila)]; %#ok<AGROW>
    end
    fprintf('\n=== BARRIDO DE u_diseno (seleccion V2 -> u_min -> optimo) ===\n');
    disp(bar_u);
end

%% 8. GUARDADO DE LA CORRIDA
fecha = datetime('now','Format','yyyyMMdd_HHmmss_SSS');
carpeta_res = fullfile(carpeta_script,'Resultados_FVM');
if ~isfolder(carpeta_res), mkdir(carpeta_res); end
id_corrida = ['Corrida_' char(fecha)]; carpeta_corrida = fullfile(carpeta_res,id_corrida);
mkdir(carpeta_corrida);
corrida = struct('fecha',fecha,'P',P,'geo',{geo},'opt',{opt},'validacion',val, ...
    'optimos',tab_opt,'ganador',gw.Modelo,'comparacion',comp,'mallas_conv',mallas_conv, ...
    'R_conv',R_conv,'sens_u',sens_u,'sens_L',sens_L,'sens_tb',sens_tb, ...
    'verificacion_analitica',verif,'campo_optimo',fin.campo,'criterio_u',criterio_u, ...
    'u_opt',u_opt,'u_min_catalogo_FVM',u_min_cat,'u_min_catalogo_V2',u_min_cat_V2, ...
    'u_curva',u_curva,'T_GPU_curva',TG_curva,'barrido_u_diseno',bar_u);
save(fullfile(carpeta_corrida,'Corrida_FVM.mat'),'corrida','-v7.3');
writetable(val,fullfile(carpeta_corrida,'Validacion_FVM_vs_V2.csv'));
writetable(tab_opt,fullfile(carpeta_corrida,'Optimos_por_perfil.csv'));
writetable(removevars(comp,'campo'),fullfile(carpeta_corrida,'Ganador_comparacion.csv'));
if ~isempty(sens_u), writetable(sens_u,fullfile(carpeta_corrida,'Sensibilidad_u.csv')); end
if ~isempty(sens_L), writetable(sens_L,fullfile(carpeta_corrida,'Sensibilidad_L.csv')); end
if ~isempty(bar_u), writetable(bar_u,fullfile(carpeta_corrida,'Barrido_u_diseno.csv')); end
if ~isempty(sens_tb), writetable(sens_tb,fullfile(carpeta_corrida,'Sensibilidad_tb_min.csv')); end
writetable(verif,fullfile(carpeta_corrida,'Verificacion_analitica.csv'));
H = ow.hist; writetable(array2table(H,'VariableNames', ...
    {'tb_mm','Hf_mm','N_min','Masa_g','R_disip_CW'}),fullfile(carpeta_corrida,'Espacio_diseno_ganador.csv'));
if isfile([mfilename('fullpath') '.m'])
    copyfile([mfilename('fullpath') '.m'],fullfile(carpeta_corrida,'Codigo_utilizado.m'));
end
fprintf('\nCorrida guardada en: %s\n',carpeta_corrida);

%% 9. GRAFICOS
ok = tab_opt.OK;
f1 = figure('Name','Masa original vs optimizada','Color','w','Position',[80 80 900 450]);
bar(categorical(tab_opt.Modelo(ok)),[tab_opt.Masa_cat_g(ok) tab_opt.Masa_opt_g(ok)]);
legend('Catalogo (L = 105 mm)','Optimo FVM','Location','northwest'); grid on;
ylabel('Masa por disipador [g]'); set(gca,'TickLabelInterpreter','none');
title(sprintf('Optimizacion de peso a u = %.2f m/s (T_{GPU} \\leq %.0f ^\\circC)',u_opt,T_gpu_diseno));

C = fin.campo;
f2 = figure('Name','Campo termico del optimo','Color','w','Position',[100 100 1150 480]);
subplot(1,2,1);
pcolor(C.x*1e3,C.y*1e3,C.Ts); shading interp; axis tight; colorbar;
xlabel('x (direccion del flujo) [mm]'); ylabel('y (altura) [mm]');
yline(tb_w*1e3,'w--','base / aleta');
title(sprintf('%s optimo: T del solido [^\\circC]',strrep(char(gw.Modelo),'_','\_')));
subplot(1,2,2); hold on; grid on;
plot(C.x_caras*1e3,C.Ta,'b-','LineWidth',1.6,'DisplayName','Aire (mezcla)');
plot(C.x*1e3,C.Ts(1,:),'r-','LineWidth',1.6,'DisplayName','Base (fila inferior)');
plot(C.x*1e3,C.Ts(end,:),'m--','LineWidth',1.6,'DisplayName','Punta de aleta');
xlabel('x [mm]'); ylabel('T [^\circC]'); legend('Location','southeast');
title('Perfiles axiales');

f3 = figure('Name','Espacio de diseno','Color','w','Position',[120 120 1000 450]);
sel = abs(H(:,1)-tb_w*1e3)<1e-9;
yyaxis left; plot(H(sel,2),H(sel,4),'o-','LineWidth',1.3); ylabel('Masa minima [g]');
yyaxis right; stairs(H(sel,2),H(sel,3),'LineWidth',1.3); ylabel('N minimo de aletas');
xline(Hf_w*1e3,'k--','Optimo'); grid on; xlabel('H_f [mm]');
title(sprintf('%s, t_b = %.2f mm: N minimo y masa vs. altura de aleta',gw.Modelo,tb_w*1e3),'Interpreter','none');

f4 = figure('Name','Convergencia y verificacion','Color','w','Position',[140 140 1100 420]);
subplot(1,2,1);
semilogx(n_vol,R_conv,'o-','LineWidth',1.4); grid on;
xlabel('Volumenes de solido por celda'); ylabel('R_{disip,c/u} [^\circC/W]');
title('Convergencia de malla del optimo');
subplot(1,2,2);
loglog(mallas_conv(:,1),err_verif,'o-','LineWidth',1.4); hold on; grid on;
loglog(mallas_conv(:,1),err_verif(1)*(mallas_conv(1,1)./mallas_conv(:,1)).^2,'k--');
legend('FVM vs. analitica','Pendiente 2','Location','southwest');
xlabel('n_x (malla refinada en x e y)'); ylabel('Error [%]');
title(sprintf('Verificacion con aleta analitica (%s)',strrep(char(gv.Modelo),'_','\_')));

% --- Flujo de calor: disipador de catalogo vs. optimizado (misma escala) ---
nom_tex = strrep(char(gw.Modelo),'_','\_');
cO = orig.campo; cF = fin.campo;
qlim = [0 max([cO.q_conv_Wm2(:); cF.q_conv_Wm2(:)])];
f6 = figure('Name','Flujo de calor 3D','Color','w','Position',[40 60 1400 560]);
ax1 = subplot(1,2,1); dibujar_disipador_3D(ax1,cO,qlim,[]);
title(ax1,{sprintf('%s de catalogo: %.0f g | T_{GPU} = %.1f ^\\circC',nom_tex,orig.Masa_g,orig.T_GPU_C), ...
    'corte a mitad del ancho (punteado: aletas no dibujadas)'});
ax2 = subplot(1,2,2); dibujar_disipador_3D(ax2,cF,qlim,cO);
title(ax2,sprintf('%s optimizado: %.0f g | T_{GPU} = %.1f ^\\circC',nom_tex,fin.Masa_g,fin.T_GPU_C));
cb = colorbar(ax2); cb.Label.String = 'Flujo de calor convectivo q'''' [W/m^2]';
set([ax1 ax2],'XLim',[0 cO.L*1e3],'YLim',[0 cO.W*1e3],'ZLim',[0 (cO.tb+cO.Hf)*1e3]);
Tlim = [min([cO.Ts(:); cF.Ts(:)]) max([cO.Ts(:); cF.Ts(:)])];
f7 = figure('Name','Corte de una aleta','Color','w','Position',[60 60 1100 650]);
ax3 = subplot(2,1,1); dibujar_corte(ax3,cO,Tlim,(cO.tb+cO.Hf)*1e3);
title(ax3,sprintf('%s de catalogo: T [^\\circC] y direccion del flujo de calor (plano medio de una aleta)',nom_tex));
ax4 = subplot(2,1,2); dibujar_corte(ax4,cF,Tlim,(cO.tb+cO.Hf)*1e3);
title(ax4,sprintf('%s optimizado (contorno punteado: catalogo)',nom_tex));
plot(ax4,[0 cO.L cO.L 0 0]*1e3,[0 0 1 1 0]*(cO.tb+cO.Hf)*1e3,'k--','LineWidth',1);
fprintf('q'''' convectivo medio/max: catalogo %.0f/%.0f W/m2 | optimo %.0f/%.0f W/m2\n', ...
    mean(cO.q_conv_Wm2(:)),max(cO.q_conv_Wm2(:)),mean(cF.q_conv_Wm2(:)),max(cF.q_conv_Wm2(:)));

figs = [f1 f2 f3 f4 f6 f7];
col_perf = lines(n_perf);   % un color fijo por perfil en todos los graficos
nom = {'Masas','Campo_termico','Espacio_diseno','Convergencia','Flujo_calor_3D','Corte_aleta'};
if estudio_u && ~isempty(sens_u)
    f5 = figure('Name','Sensibilidad','Color','w','Position',[160 160 1100 450]);
    subplot(1,2,1); hold on; grid on;
    for i = 1:n_perf
        t = sens_u(sens_u.Modelo==geo{i}.Modelo & sens_u.OK,:);
        if ~isempty(t), plot(t.u_ms,t.Masa_opt_g,'-o','Color',col_perf(i,:),'LineWidth',1.3,'DisplayName',char(geo{i}.Modelo)); end
    end
    xlabel('u [m/s]'); ylabel('Masa optima [g]'); legend('Interpreter','none','Location','best');
    title('Masa optima vs. velocidad');
    subplot(1,2,2); hold on; grid on;
    if ~isempty(sens_L)
        for i = 1:n_perf
            t = sens_L(sens_L.Modelo==geo{i}.Modelo & sens_L.OK,:);
            if ~isempty(t), plot(t.L_mm,t.Masa_opt_g,'-o','Color',col_perf(i,:),'LineWidth',1.3,'DisplayName',char(geo{i}.Modelo)); end
        end
    end
    legend('Interpreter','none','Location','best');
    xlabel('L [mm]'); ylabel('Masa optima [g]'); title(sprintf('Masa optima vs. L (u = %.2f m/s)',u_opt));
    figs(end+1) = f5; nom{end+1} = 'Sensibilidad';
end
f9 = figure('Name','Funcionamiento vs velocidad','Color','w','Position',[200 200 750 450]);
plot(u_curva,TG_curva(1,:),'-o','LineWidth',1.4,'DisplayName',sprintf('Catalogo (%.0f g)',orig.Masa_g)); hold on; grid on;
plot(u_curva,TG_curva(2,:),'-s','LineWidth',1.4,'DisplayName',sprintf('Optimizado (%.0f g)',fin.Masa_g));
yline(T_gpu_diseno,'r--','T_{GPU,diseno}','HandleVisibility','off');
if T_gpu_max>T_gpu_diseno, yline(T_gpu_max,'k-.','T_{GPU,max}','HandleVisibility','off'); end
xline(u_min_var(1),'k:',sprintf('u_{min} catalogo = %.2f',u_min_var(1)),'HandleVisibility','off','LabelHorizontalAlignment','right');
xline(u_min_var(3),'k--',sprintf('u_{min} optimo = %.2f',u_min_var(3)),'HandleVisibility','off','LabelVerticalAlignment','bottom','LabelHorizontalAlignment','left');
xlabel('Velocidad media en canal [m/s]'); ylabel('T_{GPU} [^\circC]'); legend('Location','northeast');
title(sprintf('%s: T_{GPU} vs. u (FVM)',strrep(char(gw.Modelo),'_','\_')));
figs(end+1) = f9; nom{end+1} = 'Funcionamiento_vs_u';

if estudio_tb && ~isempty(sens_tb)
    f8 = figure('Name','Sensibilidad a tb_min','Color','w','Position',[180 180 700 450]);
    hold on; grid on;
    for i = 1:n_perf
        t = sens_tb(sens_tb.Modelo==geo{i}.Modelo & sens_tb.OK,:);
        if ~isempty(t), plot(t.tb_min_mm,t.Masa_opt_g,'-o','Color',col_perf(i,:),'LineWidth',1.3,'DisplayName',char(geo{i}.Modelo)); end
    end
    xline(3.05,'k--','Min. catalogo','HandleVisibility','off');
    xlabel('Espesor minimo de base admitido t_{b,min} [mm]'); ylabel('Masa optima [g]');
    legend('Interpreter','none','Location','northwest');
    title(sprintf('Masa optima vs. t_{b,min} (u = %.2f m/s)',u_opt));
    figs(end+1) = f8; nom{end+1} = 'Sensibilidad_tb_min';
end
for a = 1:numel(figs)
    savefig(figs(a),fullfile(carpeta_corrida,[nom{a} '.fig']));
    exportgraphics(figs(a),fullfile(carpeta_corrida,[nom{a} '.png']),'Resolution',200);
end

%% ========================================================================
%  FUNCIONES LOCALES
%  ========================================================================
function tt = teertstra_h(s,L,u,A)
% Teertstra (1999), Ec. (8), (11), (19) por canal, como en V2.
Re_star = (u*s/A.nu)*s/L;
Nu_fd = Re_star*A.Pr/2;
Nu_dev = 0.664*sqrt(Re_star)*A.Pr^(1/3)*sqrt(1+3.65/sqrt(Re_star));
Nu_i = (Nu_fd^(-3)+Nu_dev^(-3))^(-1/3);
h_g = Nu_i*A.k/s;                        % referido a T de entrada
eps_i = h_g*2*L/(A.rho*A.cp*u*s);        % = h_g*Af/C, independiente de Hf
if eps_i>0 && eps_i<1, NTU = -log1p(-eps_i); else, NTU = NaN; end
h_b = A.rho*A.cp*u*s*NTU/(2*L);          % referido a T de mezcla local
tt = struct('Re_star',Re_star,'Nu_i',Nu_i,'h_g',h_g,'eps',eps_i,'NTU',NTU,'h_b',h_b);
end

function [ok,motivo] = dominio(g,Hf,L,u,P)
% Mismos criterios de validez que V2.
tt = teertstra_h(g.s,L,u,P.aire);
DH = 2*g.s*Hf/(g.s+Hf); Re_D = u*DH/P.aire.nu;
Bi = tt.h_b*g.tf/(2*g.k);
m = strings(0,1);
if Re_D>=P.Re_D_lim, m(end+1) = "RE_D"; end
if ~(tt.Re_star>=P.Re_star_min && tt.Re_star<=P.Re_star_max), m(end+1) = "RE_STAR"; end
if g.s/Hf>P.aspecto_max, m(end+1) = "ASPECTO"; end
if ~isfinite(tt.NTU), m(end+1) = "EFECTIVIDAD"; end
if ~(Bi<P.Bi_max), m(end+1) = "BIOT"; end
ok = isempty(m); motivo = strjoin(m,", ");
end

function R = R_V2(g,u,L,A)
% Resistencia global de V2: R_base + 1/(eta*h_g*Af), referida a T_in.
tt = teertstra_h(g.s,L,u,A);
Af = 2*L*g.Hf0*(g.N0-1);
m = sqrt(tt.h_g*2*(L+g.tf)/(g.k*g.tf*L));
eta = tanh(m*g.Hf0)/(m*g.Hf0);
R = g.tb0/(g.k*g.W0*L) + 1/(eta*tt.h_g*Af);
end

function R = R_celda(s,tf,tb,Hf,L,u,k,A,M)
% R de la celda con base isoterma (envoltorio: MATLAB no indexa llamadas).
o = fvm_celda(s,tf,tb,Hf,L,u,k,A,M,'T'); R = o.R;
end

function u = u_minima(fR,R_req,u_lo,u_hi)
% Menor u con R(u) <= R_req (biseccion; R decrece con u).
if fR(u_hi) > R_req, u = NaN; return; end
if fR(u_lo) <= R_req, u = u_lo; return; end
for it = 1:40
    um = (u_lo+u_hi)/2;
    if fR(um) > R_req, u_lo = um; else, u_hi = um; end
end
u = u_hi;
end

function f = fila_barrido(u,perfil,v,ok)
% Fila de la tabla del barrido de u_diseno. v = [Masa_cat u_min_cat N Hf tb
% Masa_opt u_min_opt Reduccion T_GPU_max].
f = struct('u_diseno_ms',u,'Perfil_V2',string(perfil),'Masa_cat_g',v(1), ...
    'u_min_cat_ms',v(2),'N_opt',v(3),'Hf_opt_mm',v(4),'tb_opt_mm',v(5), ...
    'Masa_opt_g',v(6),'u_min_opt_ms',v(7),'Reduccion_pct',v(8), ...
    'T_GPU_max_opt_C',v(9),'Verifica',ok);
end

function m = masa_g(g,N,Hf,tb,L)
W = N*g.tf+(N-1)*g.s;
m = g.rho*(W*L*tb + N*L*Hf*g.tf)*1e3;
end

function out = fvm_celda(s,tf,tb,Hf,L,u,k,A,M,bc,aire_fijo)
% FVM de la celda de un canal. Incognitas: T del solido (nx*ny volumenes)
% y T del aire en las caras x_1..x_nx (cara x_0 = entrada). Se resuelve el
% aumento de temperatura sobre T_in.
%  bc = 'T': base inferior isoterma a 1 (camara de vapor) -> R = 1/Q.
%  bc = 'q': flujo uniforme, 1 W por celda -> T de la cara inferior = R.
%  aire_fijo = true: aire a T_in en todo el canal (solo para verificar
%  contra la solucion analitica de aleta; no se usa en la optimizacion).
if nargin<11, aire_fijo = false; end
p = tf+s; tt = teertstra_h(s,L,u,A); h = tt.h_b;
C = A.rho*A.cp*u*s*Hf;                    % capacidad calorica de un canal
nx = M.nx; nyb = M.nyb; nyf = M.nyf; ny = nyb+nyf;
dx = L/nx; dyb = tb/nyb; dyf = Hf/nyf;
ns = nx*ny; n = ns+nx;
prof = [p*ones(nyb,1); tf*ones(nyf,1)];   % profundidad en z
dyv = [dyb*ones(nyb,1); dyf*ones(nyf,1)];
id = @(i,j) (j-1)*nx+i;
nmax = 15*ns+2*nx; I = zeros(nmax,1); J = I; V = I; c = 0; b = zeros(n,1);
gb = k*p*dx/(dyb/2);                      % conductancia hacia la cara inferior
for j = 1:ny
    for i = 1:nx
        P = id(i,j);
        if i<nx                           % conduccion en x
            g = k*prof(j)*dyv(j)/dx; Q = id(i+1,j);
            I(c+1:c+4) = [P;P;Q;Q]; J(c+1:c+4) = [P;Q;Q;P]; V(c+1:c+4) = [g;-g;g;-g]; c = c+4;
        end
        if j<ny                           % conduccion en y (serie de medias celdas)
            g = 1/((dyv(j)/2)/(k*prof(j)*dx) + (dyv(j+1)/2)/(k*prof(j+1)*dx)); Q = id(i,j+1);
            I(c+1:c+4) = [P;P;Q;Q]; J(c+1:c+4) = [P;Q;Q;P]; V(c+1:c+4) = [g;-g;g;-g]; c = c+4;
        end
        if j==1                           % cara inferior de la base
            if strcmp(bc,'T')
                c = c+1; I(c) = P; J(c) = P; V(c) = gb; b(P) = b(P)+gb;
            else
                b(P) = b(P)+dx/L;
            end
        end
        if j>nyb && aire_fijo             % conveccion a aire fijo (T = 0)
            c = c+1; I(c) = P; J(c) = P; V(c) = h*2*dx*dyf;
        elseif j>nyb                      % conveccion en las 2 caras de la aleta
            g = h*2*dx*dyf; a1 = ns+i;
            c = c+1; I(c) = P;  J(c) = P;  V(c) = g;
            c = c+1; I(c) = P;  J(c) = a1; V(c) = -g/2;
            c = c+1; I(c) = a1; J(c) = P;  V(c) = -g;
            c = c+1; I(c) = a1; J(c) = a1; V(c) = g/2;
            if i>1
                a0 = ns+i-1;
                c = c+1; I(c) = P;  J(c) = a0; V(c) = -g/2;
                c = c+1; I(c) = a1; J(c) = a0; V(c) = g/2;
            end
        end
    end
end
for i = 1:nx                              % balance del aire (C*dTa)
    a1 = ns+i; c = c+1; I(c) = a1; J(c) = a1;
    if aire_fijo, V(c) = 1; continue; end % ecuacion trivial Ta = 0
    V(c) = C;
    if i>1, c = c+1; I(c) = a1; J(c) = ns+i-1; V(c) = -C; end
end
Amat = sparse(I(1:c),J(1:c),V(1:c),n,n);
T = Amat\b;
Ts = reshape(T(1:ns),nx,ny)';             % filas: y, columnas: x
Ta = [0; T(ns+1:end)];
xc = ((1:nx)-0.5)*dx;
yc = [((1:nyb)-0.5)*dyb, tb+((1:nyf)-0.5)*dyf]';
out = struct('h',h,'tt',tt,'C',C,'x',xc,'y',yc,'x_caras',(0:nx)*dx);
if strcmp(bc,'T')
    Q = sum(gb*(1-Ts(1,:)));
    out.R = 1/Q; out.Q = Q; out.Ts = Ts/Q; out.Ta = Ta/Q;
    if aire_fijo, out.err_balance = NaN; else, out.err_balance = (C*Ta(end)-Q)/Q; end
else
    Tcara = Ts(1,:) + (1/L)/(k*p)*(dyb/2);
    out.R_media = mean(Tcara); out.R_max = max(Tcara); out.Ts = Ts; out.Ta = Ta;
    out.err_balance = C*Ta(end)-1;
end
end

function best = optimizar_perfil(g,u,L,P)
% Minima masa para un perfil: barrido de (tb, Hf) y N minimo admisible.
best = struct('ok',false,'motivo',"",'N',NaN,'Hf',NaN,'tb',NaN,'Masa_g',NaN, ...
    'R_disip',NaN,'hist',[]);
tt = teertstra_h(g.s,L,u,P.aire); Bi = tt.h_b*g.tf/(2*g.k);
if ~(tt.Re_star>=P.Re_star_min && tt.Re_star<=P.Re_star_max), best.motivo = "RE_STAR"; return; end
if ~isfinite(tt.NTU), best.motivo = "EFECTIVIDAD"; return; end
if ~(Bi<P.Bi_max), best.motivo = "BIOT"; return; end
tb_lo = min(P.tb_min,g.tb0);
if P.tb_completo, tbs = unique([tb_lo:P.paso_tb:g.tb0, g.tb0]);
else, tbs = unique([tb_lo, g.tb0]); end
Hf_lo = ceil(g.s/P.aspecto_max/1e-4)*1e-4;            % s/Hf <= aspecto_max
Hfs = unique([Hf_lo:P.paso_Hf:g.Hf0, g.Hf0]); Hfs = Hfs(Hfs>=Hf_lo-1e-12);
if isempty(Hfs), best.motivo = "ASPECTO"; return; end
hist = nan(numel(tbs)*numel(Hfs),5); r = 0;
for tb = tbs
    for Hf = Hfs
        DH = 2*g.s*Hf/(g.s+Hf);
        if u*DH/P.aire.nu >= P.Re_D_lim, continue; end
        o = fvm_celda(g.s,g.tf,tb,Hf,L,u,g.k,P.aire,P.malla,'T');
        % tolerancia relativa 1e-6: diferencia de malla busqueda/fina (la malla
% fina verifica despues el diseno elegido)
N = max(ceil(o.R/P.R_req-1e-6)+1,2);         % (N-1) celdas en paralelo
        if N>g.N0, continue; end
        m = masa_g(g,N,Hf,tb,L);
        r = r+1; hist(r,:) = [tb*1e3 Hf*1e3 N m o.R/(N-1)];
        if ~best.ok || m<best.Masa_g
            best.ok = true; best.N = N; best.Hf = Hf; best.tb = tb;
            best.Masa_g = m; best.R_disip = o.R/(N-1);
        end
    end
end
best.hist = hist(1:r,:);
if ~best.ok, best.motivo = "NO_CUMPLE_TERMICO"; end
end

function t = tabla_optimos(geo,opt,u,L)
n = numel(geo);
Modelo = strings(n,1); OK = false(n,1); motivo = strings(n,1);
[N_cat,N_opt,Hf_cat_mm,Hf_opt_mm,tb_cat_mm,tb_opt_mm,W_opt_mm,Masa_cat_g, ...
    Masa_opt_g,Reduccion_pct,R_disip_CW] = deal(nan(n,1));
for i = 1:n
    g = geo{i}; o = opt{i}; Modelo(i) = g.Modelo;
    N_cat(i) = g.N0; Hf_cat_mm(i) = g.Hf0*1e3; tb_cat_mm(i) = g.tb0*1e3;
    Masa_cat_g(i) = g.masa0_g; OK(i) = o.ok; motivo(i) = o.motivo;
    if o.ok
        N_opt(i) = o.N; Hf_opt_mm(i) = o.Hf*1e3; tb_opt_mm(i) = o.tb*1e3;
        W_opt_mm(i) = (o.N*g.tf+(o.N-1)*g.s)*1e3; Masa_opt_g(i) = o.Masa_g;
        Reduccion_pct(i) = 100*(1-o.Masa_g/g.masa0_g); R_disip_CW(i) = o.R_disip;
        motivo(i) = "OK";
    end
end
u_ms = repmat(u,n,1); L_mm = repmat(L*1e3,n,1);
t = table(Modelo,u_ms,L_mm,OK,N_cat,N_opt,Hf_cat_mm,Hf_opt_mm,tb_cat_mm,tb_opt_mm, ...
    W_opt_mm,Masa_cat_g,Masa_opt_g,Reduccion_pct,R_disip_CW,motivo);
end

function dibujar_disipador_3D(ax,c,qlim,ref)
% Disipador completo en 3D. Ejes: X = flujo, Y = ancho, Z = altura [mm].
% Caras de aleta coloreadas con el flujo convectivo local q'' = h*(Ts-Ta).
% Las caras exteriores de las aletas extremas son adiabaticas (Teertstra).
% ref (opcional): campo del disipador de catalogo, se dibuja su contorno.
hold(ax,'on');
xe = (0:numel(c.x))*c.dx*1e3;                         % bordes en x
ye = (c.tb + (0:size(c.q_conv_Wm2,1))*c.dyf)*1e3;      % bordes en altura
[Xe,Ze] = meshgrid(xe,ye);
Q = c.q_conv_Wm2; Qp = [Q, Q(:,end); Q(end,:), Q(end,end)];
p = (c.tf+c.s)*1e3; t = c.tf*1e3; Ht = (c.tb+c.Hf)*1e3;
% Vista en corte: se dibujan solo las aletas de la mitad trasera del ancho,
% asi queda expuesta la cara de una aleta interior (las aletas son
% identicas en el modelo, por eso una cara representa a todas).
j0 = floor(c.N/2)+1;
for j = j0:c.N
    z0 = (j-1)*p; z1 = z0+t;
    C0 = Qp; C1 = Qp;
    if j==c.N, C1 = zeros(size(Qp)); end          % cara exterior adiabatica
    surf(ax,Xe,z0*ones(size(Xe)),Ze,C0,'EdgeColor','none');
    surf(ax,Xe,z1*ones(size(Xe)),Ze,C1,'EdgeColor','none');
    patch(ax,[0 c.L c.L 0]*1e3,[z0 z0 z1 z1],Ht*[1 1 1 1],[0.85 0.85 0.85],'EdgeColor','none');
end
caja(ax,[0 c.L]*1e3,[0 c.W]*1e3,[0 c.tb]*1e3,[0.7 0.7 0.7],1,'-');
caja(ax,[0 c.L]*1e3,[0 (j0-1)*p],[c.tb*1e3 Ht],'none',1,':');   % aletas no dibujadas
if ~isempty(ref)
    caja(ax,[0 ref.L]*1e3,[0 ref.W]*1e3,[0 ref.tb+ref.Hf]*1e3,'none',1,'--');
end
try, colormap(ax,turbo); catch, colormap(ax,parula); end
caxis(ax,qlim); axis(ax,'equal'); grid(ax,'on'); view(ax,-38,24);
xlabel(ax,'x, flujo [mm]'); ylabel(ax,'ancho [mm]'); zlabel(ax,'altura [mm]');
end

function caja(ax,xl,yl,zl,col,alfa,estilo)
[X,Y,Z] = ndgrid(xl,yl,zl); V = [X(:) Y(:) Z(:)];
F = [1 2 4 3; 5 6 8 7; 1 2 6 5; 3 4 8 7; 1 3 7 5; 2 4 8 6];
patch(ax,'Vertices',V,'Faces',F,'FaceColor',col,'FaceAlpha',alfa, ...
    'EdgeColor',[0.2 0.2 0.2],'LineStyle',estilo,'LineWidth',1);
end

function dibujar_corte(ax,c,Tlim,H_ref_mm)
% Corte (x,y) por el plano medio de una aleta: temperatura del solido y
% direccion del flujo de calor por conduccion q = -k*grad(T).
hold(ax,'on');
pcolor(ax,c.x*1e3,c.y*1e3,c.Ts); shading(ax,'interp');
try, colormap(ax,turbo); catch, colormap(ax,parula); end
caxis(ax,Tlim); cb = colorbar(ax); cb.Label.String = 'T [\circC]';
nyb = c.nyb;
[gxb,gyb] = gradient(c.Ts(1:nyb,:),c.dx,c.dyb);
[gxf,gyf] = gradient(c.Ts(nyb+1:end,:),c.dx,c.dyf);
qx = -c.k*[gxb; gxf]; qy = -c.k*[gyb; gyf];
ix = round(linspace(1,numel(c.x),14));
iy = unique([round(linspace(1,nyb,2)), nyb+round(linspace(1,size(c.Ts,1)-nyb,8))]);
qm = hypot(qx(iy,ix),qy(iy,ix)); qm(qm==0) = 1;
[Xq,Yq] = meshgrid(c.x(ix)*1e3,c.y(iy)*1e3);
quiver(ax,Xq,Yq,qx(iy,ix)./qm,qy(iy,ix)./qm,0.5,'k');
plot(ax,[0 c.L]*1e3,[1 1]*c.tb*1e3,'w--','LineWidth',1.2);
axis(ax,'equal'); xlim(ax,[0 c.L*1e3]); ylim(ax,[0 H_ref_mm]);
xlabel(ax,'x, flujo [mm]'); ylabel(ax,'y, altura [mm]');
end

function e = evaluar(g,N,Hf,tb,L,u,P,M)
% Evaluacion completa de un diseno con la malla M.
o = fvm_celda(g.s,g.tf,tb,Hf,L,u,g.k,P.aire,M,'T');
oq = fvm_celda(g.s,g.tf,tb,Hf,L,u,g.k,P.aire,M,'q');
qc = P.q_cu/(N-1);                        % calor por celda
R = o.R/(N-1); W = N*g.tf+(N-1)*g.s;
DH = 2*g.s*Hf/(g.s+Hf); Re_D = u*DH/P.aire.nu;
Vdot = (N-1)*g.s*Hf*u; dP = 96/Re_D*(L/DH)*P.aire.rho*u^2/2;
Ts = P.T_amb + o.Ts*qc; Ta = P.T_amb + o.Ta*qc;
nyb = M.nyb; nyf = M.nyf; dx = L/M.nx; dyf = Hf/nyf;
Tam = (Ta(1:end-1)+Ta(2:end))'/2;
qf = o.h*2*dx*dyf*(Ts(nyb+1:end,:)-Tam);  % calor local de cada volumen de aleta
cuartos = zeros(1,4);
for q = 1:4, cuartos(q) = sum(qf(floor((q-1)*nyf/4)+1:floor(q*nyf/4),:),'all'); end
campo = struct('x',o.x,'y',o.y,'Ts',Ts,'x_caras',o.x_caras,'Ta',Ta,'q_aleta_W',qf, ...
    'q_conv_Wm2',o.h*(Ts(nyb+1:end,:)-Tam),'nyb',nyb,'dx',dx,'dyb',tb/nyb,'dyf',dyf, ...
    'tb',tb,'Hf',Hf,'L',L,'W',W,'N',N,'s',g.s,'tf',g.tf,'k',g.k);
e = struct('N',N,'Hf_mm',Hf*1e3,'tb_mm',tb*1e3,'W_mm',W*1e3,'Masa_g',masa_g(g,N,Hf,tb,L), ...
    'R_disip',R,'R_disip_CW',R,'T_GPU_C',P.T_amb+P.q_total*(P.R_TIM+P.R_VC)+P.q_cu*R, ...
    'T_base_C',P.T_amb+P.q_cu*R,'T_aire_salida_C',Ta(end),'Re_D',Re_D, ...
    'Re_star',o.tt.Re_star,'s_Hf',g.s/Hf,'Bi',o.h*g.tf/(2*g.k),'h_b_Wm2K',o.h, ...
    'R_flujo_unif_media_CW',oq.R_media/(N-1),'R_flujo_unif_max_CW',oq.R_max/(N-1), ...
    'CFM',Vdot*2118.88,'dP_fric_Pa',dP,'err_balance',o.err_balance, ...
    'frac_cuartos',cuartos/sum(cuartos),'campo',campo);
end