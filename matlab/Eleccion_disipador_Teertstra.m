%% ========================================================================
% SELECCION DE DISIPADORES DE PLACAS PLANAS - NVIDIA RTX 5090
% Trabajo Final 30.48 - Transferencia de Calor (ITBA)
% Modelo: Teertstra, Yovanovich, Culham y Lemczyk (1999), pp. 34-41.
% Ecs. (7)-(8), (11), (14)-(16), (18)-(19).
% Catalogo: Boyd / Aavid Aluminum Extrusion Selection Guide.
% Hipotesis: dos disipadores identicos, aire fresco en paralelo, canales
% confinados, base aproximadamente isoterma, propiedades constantes.
% El perfil axial del aire es un modelo 1D equivalente al resultado global
% de Teertstra, NO una solucion CFD ni una correlacion de h local.
% ========================================================================
clear; clc; close all;

%% 1. ESPECIFICACIONES DE LA GPU Y PRESUPUESTO TERMICO
q_total   = 575;             % [W] TGP de la GPU (hipotesis: toda al die)
T_gpu_max = 85;              % [C]
T_amb     = 35;              % [C] aire a la entrada del disipador
A_die     = 750e-6;          % [m^2]
n_disip   = 2;
q_cu      = q_total/n_disip;
R_total_max = (T_gpu_max-T_amb)/q_total;

% TIM y camara de vapor: se conservan las hipotesis del codigo original.
t_TIM = 0.05e-3; k_TIM = 73;
R_TIM = t_TIM/(k_TIM*A_die);
A_cond = 25000e-6; t_wall = 0.4e-3; k_cu = 386;
t_wick = 0.3e-3; k_wick = 40;
R_VC = t_wall/(k_cu*A_die) + t_wick/(k_wick*A_die) + ...
       t_wick/(k_wick*A_cond) + t_wall/(k_cu*A_cond);
R_disip_req_total = R_total_max-R_TIM-R_VC;
R_disip_req_cu = n_disip*R_disip_req_total;
assert(R_disip_req_cu > 0,'No queda presupuesto termico para el disipador.');

fprintf('=== PRESUPUESTO TERMICO RTX 5090 ===\n');
fprintf('R_total_max = %.6f C/W | R_TIM = %.6f C/W | R_VC = %.6f C/W\n', ...
    R_total_max,R_TIM,R_VC);
fprintf('R_disip_req (c/u) = %.6f C/W | q_c/u = %.1f W\n\n',R_disip_req_cu,q_cu);

%% 2. PARAMETROS GEOMETRICOS, DEL AIRE Y CRITERIOS DE VALIDEZ
H_max_mm = 80; W_max_mm = 137; L_corte_mm = 105;
L_corte = L_corte_mm*1e-3;
u_vec = [3 4 5 6 7];        % [m/s] velocidad MEDIA en los canales
u_diseno = 6;               % [m/s] se conserva el original; cambiar a 5 o 6

% Propiedades constantes: valores originales (Holman, Tabla A-5).
T_film_ref = (T_gpu_max+T_amb)/2;
k_aire = 0.0289; nu_aire = 19.30e-6; Pr_aire = 0.700;
rho_aire = 1.049; cp_aire = 1008;
mu_aire = rho_aire*nu_aire;

% Teertstra: rango declarado de Re* y aproximacion de placas paralelas.
Re_star_min = 0.1; Re_star_max = 100;
Re_D_lim = 2300;            % filtro laminar de ingenieria, NO umbral universal
aspecto_max = 0.20;         % s/Hf maximo adoptado; paper pide s << Hf
Bi_max = 0.1;               % criterio estricto: Bi < 0.1
entrada_frac_max = 0.10;    % umbral adoptado para entrada despreciable
n_segmentos = 200;          % resolucion del perfil axial (solucion exponencial)
assert(all(isfinite(u_vec)) && all(u_vec>0) && numel(unique(u_vec))==numel(u_vec));
assert(n_segmentos>=1 && n_segmentos==round(n_segmentos));
idx_nom = find(abs(u_vec-u_diseno)<1e-10,1);
assert(~isempty(idx_nom),'u_diseno debe pertenecer a u_vec.');
x_aire_m = linspace(0,L_corte,n_segmentos+1);
x_centros_m = (x_aire_m(1:end-1)+x_aire_m(2:end))/2;

%% 3. CARGA DEL CATALOGO
% Independiente del directorio de trabajo actual de MATLAB.
ruta_script = mfilename('fullpath');
carpeta_script = fileparts(ruta_script);
if isempty(carpeta_script), carpeta_script = pwd; end
archivo_csv = fullfile(carpeta_script,'catalogo_boyd.csv');
assert(isfile(archivo_csv),'Coloca catalogo_boyd.csv junto al archivo .m.');
catalogo = readtable(archivo_csv,'TextType','string');
columnas = {'Modelo','W_mm','H_mm','t_base_mm','t_aleta_mm','N_aletas','k_W_mK','rho_kg_m3'};
assert(all(ismember(columnas,catalogo.Properties.VariableNames)), ...
    'El CSV no contiene todas las columnas requeridas.');
n_perf = height(catalogo); n_vel = numel(u_vec);
assert(n_perf>0,'Catalogo vacio.');
fprintf('Catalogo: %d perfiles | %d velocidades\n\n',n_perf,n_vel);

%% 4. PREASIGNACION DE DATOS (filas: perfiles; columnas: velocidades)
% NaN = caso no calculado o fuera del dominio; no se extrapola Teertstra.
campos = {'Re_D','Re_s','Re_star','Gz','Le_h_m','Le_t_m','Le_h_L','Le_t_L', ...
    'caudal_m3s','CFM','m_dot_kg_s','C_aire_WK','f_D','dP_fric_Pa','P_fluido_W', ...
    'Nu_fd','Nu_dev','Nu_i','Nu_real','h_global_Wm2K','m_fin_1m','eta_fin', ...
    'G_ideal_WK','G_real_WK','efectividad_ideal','efectividad_aire', ...
    'NTU_ideal','NTU_equiv','h_bulk_ideal_eq_Wm2K','h_bulk_real_eq_Wm2K', ...
    'Bi','R_conv_aire_CW','R_disip_CW','R_total_CW','T_base_inf_C', ...
    'T_raiz_aletas_C','T_aire_salida_C','T_aire_media_C','dT_aire_C', ...
    'T_GPU_C','margen_GPU_C','error_balance_W','margen_termico_CW'};
D = struct();
for c = 1:numel(campos), D.(campos{c}) = nan(n_perf,n_vel); end
flags = {'OK_laminar','OK_Re_star','OK_aspecto','OK_Teertstra','OK_balance', ...
    'OK_Biot','OK_termico','OK_ranking','entrada_h_alcanza','entrada_t_alcanza', ...
    'entrada_h_despreciable','entrada_t_despreciable'};
for c = 1:numel(flags), D.(flags{c}) = false(n_perf,n_vel); end
D.estado = repmat("NO_EVALUADO",n_perf,n_vel);
D.T_aire_axial_C = nan(n_perf,n_vel,n_segmentos+1);
D.Q_segmento_W = nan(n_perf,n_vel,n_segmentos);
D.Q_acumulado_W = nan(n_perf,n_vel,n_segmentos+1);

G = catalogo;
for nombre = {'Hf_mm','s_mm','s_Hf','DH_mm','A_flujo_m2','Af_activa_m2', ...
        'A_base_m2','Ac_fin_m2','P_fin_m','V_base_m3','V_aletas_m3','Masa_g','R_base_CW'}
    G.(nombre{1}) = nan(n_perf,1);
end
G.OK_geom = false(n_perf,1);

%% 5. EVALUACION TERMO-FLUIDODINAMICA
for i = 1:n_perf
    W = G.W_mm(i)*1e-3; H = G.H_mm(i)*1e-3;
    tb = G.t_base_mm(i)*1e-3; tf = G.t_aleta_mm(i)*1e-3;
    N = G.N_aletas(i); k_m = G.k_W_mK(i); rho_m = G.rho_kg_m3(i);
    if ~all(isfinite([W H tb tf N k_m rho_m])) || ...
       any([W H tb tf k_m rho_m]<=0) || N<2 || N~=round(N)
        D.estado(i,:) = "GEOMETRIA_INVALIDA"; continue;
    end
    Hf = H-tb; s = (W-N*tf)/(N-1);
    G.Hf_mm(i)=Hf*1e3; G.s_mm(i)=s*1e3;
    if Hf<=0 || s<=0 || G.H_mm(i)>H_max_mm || G.W_mm(i)>W_max_mm
        D.estado(i,:) = "GEOMETRIA_INVALIDA"; continue;
    end
    G.OK_geom(i)=true;
    DH = 2*s*Hf/(s+Hf);     % conducto rectangular con cubierta superior
    A_flujo = (N-1)*s*Hf;
    % Paper: N-1 canales activos, dos caras por canal. No se cuentan caras
    % exteriores, base expuesta ni punta; se supone punta adiabatica.
    Af_activa = 2*L_corte*Hf*(N-1);
    Ac_fin = tf*L_corte;
    P_fin = 2*(L_corte+tf); % Ec. (15)-(17) de Teertstra
    R_base = tb/(k_m*W*L_corte); % conduccion 1D adicional al paper
    V_base = W*L_corte*tb; V_aletas = N*L_corte*Hf*tf;
    G.s_Hf(i)=s/Hf; G.DH_mm(i)=DH*1e3; G.A_flujo_m2(i)=A_flujo;
    G.Af_activa_m2(i)=Af_activa; G.A_base_m2(i)=W*L_corte;
    G.Ac_fin_m2(i)=Ac_fin; G.P_fin_m(i)=P_fin;
    G.V_base_m3(i)=V_base; G.V_aletas_m3(i)=V_aletas;
    G.Masa_g(i)=rho_m*(V_base+V_aletas)*1e3; G.R_base_CW(i)=R_base;

    for j = 1:n_vel
        u = u_vec(j);
        Re_D = u*DH/nu_aire;
        Re_s = u*s/nu_aire;
        Re_star = Re_s*s/L_corte;
        D.Re_D(i,j)=Re_D; D.Re_s(i,j)=Re_s; D.Re_star(i,j)=Re_star;
        D.Gz(i,j)=Re_D*Pr_aire*DH/L_corte;
        D.OK_laminar(i,j)=Re_D<Re_D_lim;
        D.OK_Re_star(i,j)=Re_star>=Re_star_min && Re_star<=Re_star_max;
        D.OK_aspecto(i,j)=s/Hf<=aspecto_max;
        D.OK_Teertstra(i,j)=D.OK_laminar(i,j) && D.OK_Re_star(i,j) && D.OK_aspecto(i,j);

        % Longitudes de entrada: estimaciones clasicas de orden de magnitud
        % con DH. Solo se informan para los casos clasificados laminares.
        % No se exige L_e << L para Teertstra: contempla el desarrollo.
        if D.OK_laminar(i,j)
            Le_h = 0.05*Re_D*DH;
            Le_t = 0.05*Re_D*Pr_aire*DH;
            D.Le_h_m(i,j)=Le_h; D.Le_t_m(i,j)=Le_t;
            D.Le_h_L(i,j)=Le_h/L_corte; D.Le_t_L(i,j)=Le_t/L_corte;
            D.entrada_h_alcanza(i,j)=Le_h<=L_corte;
            D.entrada_t_alcanza(i,j)=Le_t<=L_corte;
            D.entrada_h_despreciable(i,j)=Le_h/L_corte<=entrada_frac_max;
            D.entrada_t_despreciable(i,j)=Le_t/L_corte<=entrada_frac_max;
        end

        % Caudal y capacidad calorica (independientes del modelo termico).
        Vdot = A_flujo*u; mdot = rho_aire*Vdot; C_aire = mdot*cp_aire;
        D.caudal_m3s(i,j)=Vdot; D.CFM(i,j)=Vdot*2118.88;
        D.m_dot_kg_s(i,j)=mdot; D.C_aire_WK(i,j)=C_aire;
        % Estimacion hidraulica original: Darcy, placas paralelas,
        % flujo laminar DESARROLLADO. No incluye entrada ni perdidas locales.
        % No se usa Blasius fuera de rango ni se inventa una curva de ventilador.
        if D.OK_laminar(i,j)
            f_D = 96/Re_D;
            dP = f_D*(L_corte/DH)*rho_aire*u^2/2;
            D.f_D(i,j)=f_D; D.dP_fric_Pa(i,j)=dP; D.P_fluido_W(i,j)=dP*Vdot;
        end

        if ~D.OK_Teertstra(i,j)
            motivo = strings(0,1);
            if ~D.OK_laminar(i,j), motivo(end+1)="RE_D"; end
            if ~D.OK_Re_star(i,j), motivo(end+1)="RE_STAR"; end
            if ~D.OK_aspecto(i,j), motivo(end+1)="ASPECTO"; end
            D.estado(i,j)="FUERA_DOMINIO: "+strjoin(motivo,", ");
            continue;
        end

        % --- Teertstra (1999), Ec. (8), (11), (19) ---
        % Nusselt basado en s y en (T_base - T_aire_entrada).
        Nu_fd = Re_star*Pr_aire/2;
        Nu_dev = 0.664*sqrt(Re_star)*Pr_aire^(1/3)* ...
                 sqrt(1+3.65/sqrt(Re_star));
        Nu_i = (Nu_fd^(-3)+Nu_dev^(-3))^(-1/3);
        h_global = Nu_i*k_aire/s;
        % Eficiencia del paper (punta adiabatica). h_global no es h local.
        m_fin = sqrt(h_global*P_fin/(k_m*Ac_fin));
        eta_fin = tanh(m_fin*Hf)/(m_fin*Hf);
        Nu_real = eta_fin*Nu_i;
        G_ideal = h_global*Af_activa;
        G_real = eta_fin*G_ideal;
        eps_ideal = G_ideal/C_aire;
        eps_real = G_real/C_aire;
        D.Nu_fd(i,j)=Nu_fd; D.Nu_dev(i,j)=Nu_dev;
        D.Nu_i(i,j)=Nu_i; D.Nu_real(i,j)=Nu_real;
        D.h_global_Wm2K(i,j)=h_global; D.m_fin_1m(i,j)=m_fin;
        D.eta_fin(i,j)=eta_fin; D.G_ideal_WK(i,j)=G_ideal; D.G_real_WK(i,j)=G_real;
        D.efectividad_ideal(i,j)=eps_ideal; D.efectividad_aire(i,j)=eps_real;
        % Una superficie isoterma no puede ceder mas de C_aire*(Ts-Tin).
        % Si las propiedades/tablas o la correlacion violan ese limite,
        % se marca el caso en lugar de forzar una solucion no fisica.
        if ~(isfinite(eps_ideal) && eps_ideal>0 && eps_ideal<1 && eps_real>0 && eps_real<1)
            D.estado(i,j)="EFECTIVIDAD_INVALIDA"; continue;
        end

        % --- Resistencia total, sin resistencia del aire adicional ---
        % G_real ya esta referido a Tin. Agregar 1/(2*mdot*cp) duplicaria
        % el calentamiento del aire incluido en la correlacion.
        R_conv_aire = 1/G_real;
        R_disip = R_base+R_conv_aire;
        R_total = R_TIM+R_VC+R_disip/n_disip;
        T_raiz = T_amb+q_cu*R_conv_aire;
        T_base_inf = T_raiz+q_cu*R_base;
        T_GPU = T_amb+q_total*R_total;

        % --- Reconstruccion axial 1D consistente con Teertstra ---
        % Se obtiene un NTU equivalente del balance global:
        % eps = 1-exp(-NTU). Se mantiene T_raiz constante, y una
        % conductancia distribuida uniforme equivalente, NO h local real.
        % La solucion exponencial satisface exactamente Q=mdot*cp*dT.
        NTU_ideal = -log1p(-eps_ideal);
        NTU_eq = -log1p(-eps_real);
        h_bulk_ideal_eq = C_aire*NTU_ideal/Af_activa;
        h_bulk_real_eq = C_aire*NTU_eq/(eta_fin*Af_activa);
        T_axial = T_amb+(T_raiz-T_amb)*(-expm1(-NTU_eq*x_aire_m/L_corte));
        Q_acum = C_aire*(T_axial-T_amb);
        Q_seg = diff(Q_acum);
        T_media = T_raiz-(T_raiz-T_amb)*eps_real/NTU_eq;
        error_balance = sum(Q_seg)-q_cu;
        D.OK_balance(i,j)=abs(error_balance)<=1e-8*max(q_cu,1);

        % Bi transversal: se usa una estimacion de h referido al aire de
        % mezcla, no h_global referido a Tin. Se toma el equivalente de
        % aletas ideales o reales, el mayor de ambos, como cribado prudente.
        % No es una cota rigurosa del pico de h local de la entrada.
        Bi = max(h_bulk_ideal_eq,h_bulk_real_eq)*tf/(2*k_m);
        D.NTU_ideal(i,j)=NTU_ideal; D.NTU_equiv(i,j)=NTU_eq;
        D.h_bulk_ideal_eq_Wm2K(i,j)=h_bulk_ideal_eq;
        D.h_bulk_real_eq_Wm2K(i,j)=h_bulk_real_eq;
        D.Bi(i,j)=Bi; D.OK_Biot(i,j)=Bi<Bi_max;
        D.R_conv_aire_CW(i,j)=R_conv_aire; D.R_disip_CW(i,j)=R_disip;
        D.R_total_CW(i,j)=R_total; D.T_base_inf_C(i,j)=T_base_inf;
        D.T_raiz_aletas_C(i,j)=T_raiz; D.T_GPU_C(i,j)=T_GPU;
        D.T_aire_salida_C(i,j)=T_axial(end); D.T_aire_media_C(i,j)=T_media;
        D.dT_aire_C(i,j)=T_axial(end)-T_amb;
        D.margen_GPU_C(i,j)=T_gpu_max-T_GPU;
        D.margen_termico_CW(i,j)=R_disip_req_cu-R_disip;
        D.error_balance_W(i,j)=error_balance;
        D.T_aire_axial_C(i,j,:)=reshape(T_axial,1,1,[]);
        D.Q_acumulado_W(i,j,:)=reshape(Q_acum,1,1,[]);
        D.Q_segmento_W(i,j,:)=reshape(Q_seg,1,1,[]);
        D.OK_termico(i,j)=R_disip<=R_disip_req_cu;
        D.OK_ranking(i,j)=G.OK_geom(i) && D.OK_Teertstra(i,j) && ...
                         D.OK_Biot(i,j) && D.OK_balance(i,j) && D.OK_termico(i,j);
        D.estado(i,j)="OK";
        if ~D.OK_balance(i,j), D.estado(i,j)="ERROR_BALANCE";
        elseif ~D.OK_Biot(i,j), D.estado(i,j)="NO_CUMPLE_BIOT";
        elseif ~D.OK_termico(i,j), D.estado(i,j)="NO_CUMPLE_TERMICO";
        end
    end
end

%% 6. TABLAS Y RANKING (sin redondear antes de decidir)
% Tabla larga: una fila por perfil y velocidad; compatible con Excel/CSV.
resultados_todos = G(repmat((1:n_perf)',n_vel,1),:);
resultados_todos.u_ms = repelem(u_vec(:),n_perf);
for c = 1:numel(campos)
    M = D.(campos{c}); resultados_todos.(campos{c}) = M(:);
end
for c = 1:numel(flags)
    M = D.(flags{c}); resultados_todos.(flags{c}) = M(:);
end
resultados_todos.estado = D.estado(:);
resultados_nominal = resultados_todos(resultados_todos.u_ms==u_diseno,:);
validos = sortrows(resultados_nominal(resultados_nominal.OK_ranking,:),{'Masa_g','R_disip_CW'});
ranking_por_velocidad = cell(n_vel,1);
for j = 1:n_vel
    seleccion = resultados_todos.u_ms==u_vec(j) & resultados_todos.OK_ranking;
    ranking_por_velocidad{j} = sortrows(resultados_todos(seleccion,:),{'Masa_g','R_disip_CW'});
end
fprintf('=== RESULTADOS NOMINALES (u = %.1f m/s) ===\n',u_diseno);
columnas_resumen = {'Modelo','Masa_g','Re_D','Re_star','Bi','Le_h_L','Le_t_L', ...
    'R_disip_CW','T_GPU_C','T_aire_salida_C','CFM','dP_fric_Pa','estado'};
disp(resultados_nominal(:,columnas_resumen));
fprintf('=== RANKING POR VELOCIDAD ===\n');
for j = 1:n_vel
    r = ranking_por_velocidad{j};
    if isempty(r)
        fprintf('u = %.1f m/s: ningun candidato valido.\n',u_vec(j));
    else
        fprintf('u = %.1f m/s: %s | %.1f g | R = %.4f C/W | T_GPU = %.2f C\n', ...
            u_vec(j),char(r.Modelo(1)),r.Masa_g(1),r.R_disip_CW(1),r.T_GPU_C(1));
    end
end
fprintf('Casos fuera del dominio de Teertstra: %d\n',sum(repmat(G.OK_geom,1,n_vel) & ~D.OK_Teertstra,'all'));

%% 7. GUARDADO AUTOMATICO DE LA CORRIDA (antes de graficar)
% Un directorio distinto por ejecucion, aun si se repite el mismo instante.
% Se guardan todas las variables pertinentes en una sola estructura.
fecha = datetime('now','Format','yyyyMMdd_HHmmss_SSS');
carpeta_resultados = fullfile(carpeta_script,'Resultados_Teertstra');
if ~isfolder(carpeta_resultados), mkdir(carpeta_resultados); end
id_base = ['Corrida_' char(fecha)]; id_corrida = id_base; sufijo=1;
while isfolder(fullfile(carpeta_resultados,id_corrida))
    id_corrida = sprintf('%s_%03d',id_base,sufijo); sufijo=sufijo+1;
end
carpeta_corrida = fullfile(carpeta_resultados,id_corrida); mkdir(carpeta_corrida);

corrida = struct();
corrida.version = 'Teertstra_1.0'; corrida.fecha = fecha; corrida.id = id_corrida;
corrida.modelo = 'Teertstra (1999) global + reconstruccion axial exponencial equivalente';
corrida.fuente = 'Analytical Forced Convection Modeling of Plate Fin Heat Sinks, IEEE SEMI-THERM, 1999, pp. 34-41';
corrida.hipotesis = { 'Dos disipadores identicos con aire fresco en paralelo'; ...
    'Base isoterma equivalente; conduccion de base 1D; canales confinados'; ...
    'Teertstra: N-1 canales; punta, base expuesta y caras exteriores sin intercambio'; ...
    'Propiedades del aire constantes; perfil axial equivalente, no CFD'; ...
    'Presion: friccion laminar desarrollada, sin perdidas localizadas'; ...
    'Bi basado en h equivalente; no verifica picos locales en la entrada'; ...
    'Filtro Re_D y aspecto son criterios de ingenieria, no limites exactos del paper' };
corrida.parametros = struct('q_total_W',q_total,'q_cu_W',q_cu,'n_disip',n_disip, ...
    'T_gpu_max_C',T_gpu_max,'T_amb_C',T_amb,'A_die_m2',A_die,'t_TIM_m',t_TIM, ...
    'k_TIM_WmK',k_TIM,'A_cond_m2',A_cond,'t_wall_m',t_wall,'k_cu_WmK',k_cu, ...
    't_wick_m',t_wick,'k_wick_WmK',k_wick,'H_max_mm',H_max_mm,'W_max_mm',W_max_mm, ...
    'L_corte_mm',L_corte_mm,'L_corte_m',L_corte,'u_vec_ms',u_vec,'u_diseno_ms',u_diseno, ...
    'idx_nom',idx_nom,'n_segmentos',n_segmentos,'Re_star_min',Re_star_min, ...
    'Re_star_max',Re_star_max,'Re_D_lim',Re_D_lim,'aspecto_max',aspecto_max, ...
    'Bi_max',Bi_max,'entrada_frac_max',entrada_frac_max);
corrida.aire = struct('T_film_ref_C',T_film_ref,'k_WmK',k_aire,'nu_m2s',nu_aire, ...
    'Pr',Pr_aire,'rho_kgm3',rho_aire,'cp_JkgK',cp_aire,'mu_Pas',mu_aire);
corrida.presupuesto = struct('R_total_max_CW',R_total_max,'R_TIM_CW',R_TIM, ...
    'R_VC_CW',R_VC,'R_disip_eq_max_CW',R_disip_req_total,'R_disip_cu_max_CW',R_disip_req_cu);
corrida.catalogo_original = catalogo; corrida.geometria = G;
corrida.datos = D; corrida.x_aire_m = x_aire_m; corrida.x_centros_m = x_centros_m;
corrida.resultados_todos = resultados_todos; corrida.resultados_nominal = resultados_nominal;
corrida.validos_nominal = validos; corrida.ranking_por_velocidad = ranking_por_velocidad;
corrida.ruta = carpeta_corrida;
archivo_mat = fullfile(carpeta_corrida,'Corrida.mat');
save(archivo_mat,'corrida','-v7.3');
writetable(resultados_todos,fullfile(carpeta_corrida,'Resultados_todos.csv'));
writetable(resultados_nominal,fullfile(carpeta_corrida,'Resultados_nominal.csv'));
writetable(validos,fullfile(carpeta_corrida,'Ranking_nominal.csv'));
for j=1:n_vel
    writetable(ranking_por_velocidad{j},fullfile(carpeta_corrida,sprintf('Ranking_u_%02d.csv',j)));
end
copyfile(archivo_csv,fullfile(carpeta_corrida,'catalogo_boyd.csv'));
if isfile([ruta_script '.m'])
    copyfile([ruta_script '.m'],fullfile(carpeta_corrida,'Codigo_utilizado.m'));
end
fprintf('\nCorrida guardada en: %s\n',carpeta_corrida);

%% 8. GRAFICOS (casos fuera de dominio: NaN, no se extrapolan)
f1 = figure('Name','Seleccion de disipador - Teertstra','Color','w','Position',[100 100 1150 480]);
subplot(1,2,1); hold on; grid on;
for i=1:n_perf
    if any(isfinite(D.R_disip_CW(i,:)))
        plot(u_vec,D.R_disip_CW(i,:),'-o','LineWidth',1.4,'DisplayName',char(G.Modelo(i)));
    end
end
yline(R_disip_req_cu,'--r',sprintf('Limite = %.4f C/W',R_disip_req_cu),'HandleVisibility','off');
xlabel('Velocidad media en canal [m/s]'); ylabel('R_{disip,c/u} [^\circC/W]');
title('Resistencia termica vs. velocidad'); legend('Location','best','Interpreter','none');
subplot(1,2,2); hold on; grid on;
idx=find(isfinite(D.R_disip_CW(:,idx_nom)));
scatter(G.Masa_g(idx),D.R_disip_CW(idx,idx_nom),55,'filled');
for i=idx(:)'
    text(G.Masa_g(i)+8,D.R_disip_CW(i,idx_nom),char(G.Modelo(i)),'Interpreter','none','FontSize',8);
end
yline(R_disip_req_cu,'--r'); xlabel('Masa por disipador [g]'); ylabel('R_{disip,c/u} [^\circC/W]');
title(sprintf('Masa vs. resistencia a %.1f m/s',u_diseno));

f2=figure('Name','Temperatura axial del aire','Color','w','Position',[120 120 1050 460]);
subplot(1,2,1); hold on; grid on;
for i=idx(:)'
    plot(x_aire_m*1e3,reshape(D.T_aire_axial_C(i,idx_nom,:),1,[]), ...
        'LineWidth',1.4,'DisplayName',char(G.Modelo(i)));
end
xlabel('Posicion axial [mm]'); ylabel('T_{aire} [^\circC]');
title(sprintf('Perfiles equivalentes a %.1f m/s',u_diseno)); legend('Location','best','Interpreter','none');
subplot(1,2,2); hold on; grid on;
% Se muestra el ganador nominal o, si no hay, el perfil de menor R nominal.
if ~isempty(validos)
    i_ref=find(G.Modelo==validos.Modelo(1),1);
elseif ~isempty(idx)
    [~,pos]=min(D.R_disip_CW(idx,idx_nom)); i_ref=idx(pos);
else
    i_ref=[];
end
if ~isempty(i_ref)
    for j=1:n_vel
        if isfinite(D.R_disip_CW(i_ref,j))
            plot(x_aire_m*1e3,reshape(D.T_aire_axial_C(i_ref,j,:),1,[]), ...
                'LineWidth',1.5,'DisplayName',sprintf('%.1f m/s',u_vec(j)));
        end
    end
    title(char(G.Modelo(i_ref)),'Interpreter','none'); legend('Location','best');
else
    title('Sin casos validos para graficar');
end
xlabel('Posicion axial [mm]'); ylabel('T_{aire} [^\circC]');

f3=figure('Name','Longitudes de entrada','Color','w','Position',[140 140 1050 460]);
subplot(1,2,1); hold on; grid on;
for i=1:n_perf
    if any(isfinite(D.Le_h_L(i,:)))
        plot(u_vec,D.Le_h_L(i,:),'-o','DisplayName',char(G.Modelo(i)));
    end
end
yline(1,'--k','L_e = L','HandleVisibility','off');
yline(entrada_frac_max,':r','Entrada despreciable','HandleVisibility','off');
xlabel('Velocidad [m/s]'); ylabel('L_{e,h}/L'); title('Entrada hidrodinamica');
legend('Location','best','Interpreter','none');
subplot(1,2,2); hold on; grid on;
for i=1:n_perf
    if any(isfinite(D.Le_t_L(i,:)))
        plot(u_vec,D.Le_t_L(i,:),'-o','DisplayName',char(G.Modelo(i)));
    end
end
yline(1,'--k','L_e = L','HandleVisibility','off');
yline(entrada_frac_max,':r','Entrada despreciable','HandleVisibility','off');
xlabel('Velocidad [m/s]'); ylabel('L_{e,t}/L'); title('Entrada termica');

figs = [f1 f2 f3]; nombres_fig = {'Seleccion','Temperatura_aire','Longitudes_entrada'};
for a=1:numel(figs)
    savefig(figs(a),fullfile(carpeta_corrida,[nombres_fig{a} '.fig']));
    exportgraphics(figs(a),fullfile(carpeta_corrida,[nombres_fig{a} '.png']),'Resolution',200);
end
fprintf('Para recuperar la corrida: S = load(''%s'');\n',archivo_mat);
fprintf('Ejemplo: S.corrida.datos.T_aire_axial_C(perfil,velocidad,:)\n');
