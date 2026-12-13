clear
clc

%DATOS
lcaso=3;
l=[0.01,0.05,0.1,0.2,0.3,0.5,1.5];
dcaso=1;
d=[1,0.8,1.2,1.5];
cg0=1;
ce0=0;
w0=1;
t0=w0*0;
tf=w0*1000;
n=2000000;
tspan=[t0,tf];

%METODOS
[Pg78,Pe78,c,t]=schro78(l(lcaso),d(dcaso),cg0,ce0,tspan,'true');
[Pg45,Pe45,~]=schro45(l(lcaso),d(dcaso),cg0,ce0,t,'true');
[PgEU,PeEU,ti,~,~]=euler(l(lcaso),d(dcaso),cg0,ce0,tspan,n,'true');
[PgODE,PeODE,~,~]=RWA(w0,l(lcaso),d(dcaso),cg0,ce0,t,1);
[PgEULER,PeEULER,~,~]=RWA(w0,l(lcaso),d(dcaso),cg0,ce0,ti,0);

%ERROR Schro45
eg=abs(Pg45-PgODE);
ee=abs(Pe45-PeODE);
figure
sgtitle('Error Ode45')
plot(t, eg, 'b', 'LineWidth', 1.5)
hold on
plot(t, ee, 'r', 'LineWidth', 1.5)
grid on
legend({'$P_g(\tau)$', '$P_e(\tau)$'},'Interpreter', 'latex')
xlabel('$\tau$', 'Interpreter', 'latex');

%ERROR Schro78
eg78=abs(Pg78-PgODE);
ee78=abs(Pe78-PeODE);
figure
sgtitle('Error Ode78')
plot(t, eg78, 'b', 'LineWidth', 1.5)
hold on
plot(t, ee78, 'r', 'LineWidth', 1.5)
grid on
legend({'$P_g(\tau)$', '$P_e(\tau)$'},'Interpreter', 'latex')
xlabel('$\tau$', 'Interpreter', 'latex');

%ERROR Euler
e_g=abs(PgEU-PgEULER);
e_e=abs(PeEU-PeEULER);
figure
sgtitle('Error Euler')
plot(ti, e_g, 'b', 'LineWidth', 1.5)
hold on
plot(ti, e_e, 'r', 'LineWidth', 1.5)
grid on
legend({'$P_g(\tau)$', '$P_e(\tau)$'},'Interpreter', 'latex')
xlabel('$\tau$', 'Interpreter', 'latex');

% ESFERA DE BLOCH
% ver=0;
% S2(c, tspan,ver)

% %CORRIEMIENTO DE BLOCH-SIEGERT
% e=0.5;
% nt=200;
% metodo='ode45';
% dmax = Bloch_siegert(l(lcaso),e, cg0,ce0,tspan,nt,n,metodo);

function [dmax] = Bloch_siegert(l, e, cg0, ce0, tspan, n, nt, metodo)
d = linspace(1 - e, 1 + e, n);
Pm = zeros(1, n);

for i = 1:n
    switch lower(metodo)
        case 'euler'
            [~, P_e, ~, ~, ~] = euler(l, d(i), cg0, ce0, tspan, nt, false);
        case 'ode78'
            [~, P_e, ~, ~] = schro78(l, d(i), cg0, ce0, tspan, false);
        case 'ode45'
            [~, P_e, ~] = schro45(l, d(i), cg0, ce0, tspan, false);
        otherwise
            error('Método "%s" no reconocido. Usa "euler", "ode78" u "ode45".', metodo);
    end
    Pm(i) = mean(P_e);
end

[~, indice] = max(Pm);
dmax = d(indice);

figure;
plot(d, Pm, 'LineWidth', 1.5);
xlabel('\Delta');
ylabel('\langle P \rangle_t');
title('Transferencia promedio vs \Delta');
grid on;
end

function [P_g,P_e,t,cgt,cet]=euler(l,d,cg0,ce0,tspan,n,ploteo)
t=linspace(tspan(1),tspan(2),n);
cgt=zeros(1,n);
cet=zeros(1,n);
cgt(1) = cg0;
cet(1) = ce0;
dt=t(2)-t(1);

for i=1:n-1
    dcg=0.5*1i*cgt(i) +1i*l.*cos(d.*t(i)).*cet(i);
    dce=-0.5*1i*cet(i) +1i*l.*cos(d.*t(i)).*cgt(i);
    cgt(i+1)=cgt(i)+ dt*dcg;
    cet(i+1)=cet(i)+ dt*dce;
end
P_g=abs(cgt.^2);
P_e=abs(cet.^2);

switch ploteo
    case 'true'
        figure
        sgtitle('Método de Euler')
        plot(t,P_g,'b',LineWidth=1.5)
        hold on
        plot(t,P_e,'r',LineWidth=1.5)
        plot(t,P_e+P_g,'g',LineWidth=1.5)
        grid on
        legend({'$P_g(\tau)$', '$P_e(\tau)$'},'Interpreter', 'latex')
        xlabel('$\tau$', 'Interpreter', 'latex');
        ylabel('P');

        figure
        sgtitle('Inversión de población Euler')
        plot(t,P_g-P_e,LineWidth=1.5);
        grid on
    case 'false'
end
end

function  [P_g,P_e,cgt,cet]=RWA(w0,l,de,cg0,ce0,t,plo)
w=de*w0;
om=l*w0;
d=w-w0;
omR=sqrt(om^2+d^2);
cgt=(cos(omR.*t/2)+1i*d/omR*sin(omR.*t/2))*cg0 + (1i*om/omR)*sin(omR.*t/2)*ce0;
cet= (1i*om/omR)*sin(omR.*t/2)*cg0 + (cos(omR.*t/2) - 1i*d/omR*sin(omR.*t/2))*ce0;
P_g = abs(cgt).^2;
P_e = abs(cet).^2;

if plo==1
    figure
    sgtitle('RWA')
    plot(t, P_g, 'LineWidth', 1.5,Color='b')
    hold on
    plot(t, P_e, 'LineWidth', 1.5,Color='r')
    plot(t, P_e+P_g, 'LineWidth', 1.5,Color='g')
    hold off
    grid on
    ylim([-0.5, 1.5])
    legend({'$P_g(\tau)$', '$P_e(\tau)$'},'Interpreter', 'latex')
    xlabel('$\tau$', 'Interpreter', 'latex');
    ylabel('P');
end
end

function S2(c,tspan,ver)
if ver==0

else
    % Asegurar vectores fila y normalizar por seguridad
    t=tspan;
    cg=c(:,1);
    ce=c(:,2);
    cg = cg(:).';
    ce = ce(:).';
    norma = sqrt(abs(cg).^2 + abs(ce).^2);
    cg = cg ./ norma;
    ce = ce ./ norma;

    % --- 2. COORDENADAS EN LA ESFERA DE BLOCH ---
    x = 2 * real(conj(cg) .* ce);
    y = 2 * imag(conj(cg) .* ce);
    z = abs(cg).^2 - abs(ce).^2;

    % --- 3. DIBUJAR ESFERA BASE ---
    figure('Color', 'w');
    [sx, sy, sz] = sphere(50);
    surf(sx, sy, sz, ...
        'FaceColor', [0.85 0.92 1.0], ...
        'FaceAlpha', 0.20, ...
        'EdgeColor', [0.65 0.78 0.92], ...
        'EdgeAlpha', 0.30);
    hold on; axis equal; grid on;

    lim = 1.3;
    plot3([-lim lim], [0 0], [0 0], 'k--', 'LineWidth', 0.8);
    plot3([0 0], [-lim lim], [0 0], 'k--', 'LineWidth', 0.8);
    plot3([0 0], [0 0], [-lim lim], 'k--', 'LineWidth', 0.8);

    % Ecuador y etiquetas de estados |g> y |e>
    ang = linspace(0, 2*pi, 200);
    plot3(cos(ang), sin(ang), zeros(size(ang)), ':', 'Color', [0.4 0.4 0.4]);

    text(0, 0,  1.15, '|g\rangle', 'FontSize', 12, 'HorizontalAlignment', 'center');
    text(0, 0, -1.15, '|e\rangle', 'FontSize', 12, 'HorizontalAlignment', 'center');
    text(lim*1.05, 0, 0, 'X', 'FontWeight', 'bold');
    text(0, lim*1.05, 0, 'Y', 'FontWeight', 'bold');
    text(0, 0, lim*1.05, 'Z', 'FontWeight', 'bold');

    % Punto inicial (verde) y final (azul)
    scatter3(x(1), y(1), z(1), 60, [0.1 0.7 0.2], 'filled', 'DisplayName', 'Inicio t_0');
    scatter3(x(end), y(end), z(end), 60, [0.1 0.3 0.85], 'filled', 'DisplayName', 'Final t_f');

    % --- 4. ANIMACIÓN DE LA TRAYECTORIA ---
    h_traj = plot3(x(1), y(1), z(1), 'Color', [0.85 0.15 0.15], 'LineWidth', 2, 'DisplayName', 'Trayectoria');
    h_vec  = quiver3(0, 0, 0, x(1), y(1), z(1), 0, 'Color', [0.85 0.15 0.15], 'LineWidth', 2.2, 'MaxHeadSize', 0.25);
    h_pt   = scatter3(x(1), y(1), z(1), 50, [0.85 0.15 0.15], 'filled');

    xlim([-lim lim]); ylim([-lim lim]); zlim([-lim lim]);
    xlabel('X'); ylabel('Y'); zlabel('Z');
    view(135, 25);

    paso = max(1, floor(length(t)/150)); % Controla la velocidad de animación
    for k = 1:paso:length(t)
        set(h_traj, 'XData', x(1:k), 'YData', y(1:k), 'ZData', z(1:k));
        set(h_vec,  'UData', x(k),   'VData', y(k),   'WData', z(k));
        set(h_pt,   'XData', x(k),   'YData', y(k),   'ZData', z(k));
        title(sprintf('Dinámica en la esfera de Bloch | t = %.2f', t(k)));
        drawnow;
    end

    % Asegurar que el último punto quede dibujado
    set(h_traj, 'XData', x, 'YData', y, 'ZData', z);
    set(h_vec,  'UData', x(end), 'VData', y(end), 'WData', z(end));
    set(h_pt,   'XData', x(end), 'YData', y(end), 'ZData', z(end));
    hold off;
end
end

function [P_g,P_e,c]=schro45(l, d, cg0, ce0,t,ploteo)
c0 = [cg0; ce0];

f = @(t, c) [(1i/2)*c(1) + 1i*l*cos(d*t)*c(2); (-1i/2)*c(2) + 1i*l*cos(d*t)*c(1)];

[~, c] = ode45(f, t, c0);
P_g = abs(c(:, 1)).^2;
P_e = abs(c(:, 2)).^2;
switch ploteo
    case 'true'
        figure
        sgtitle('Método Ode45')
        plot(t, P_g, 'LineWidth', 1.5,Color='b')
        hold on
        plot(t, P_e, 'LineWidth', 1.5,Color='r')
        plot(t, P_e+P_g, 'LineWidth', 1.5,Color='g')
        hold off
        grid on
        ylim([-0.5, 1.5])
        legend({'$P_g(\tau)$', '$P_e(\tau)$'},'Interpreter', 'latex')
        xlabel('$\tau$', 'Interpreter', 'latex');
        ylabel('P');

        figure
        sgtitle('Inversión de población Ode45')
        plot(t,P_g-P_e,LineWidth=1.5);
        grid on
        ylim([-1.5, 1.5])
    case 'false'
end
end

function [P_g, P_e, c, t] = schro78(l, d, cg0, ce0, tspan,ploteo)
c0 = [cg0; ce0];
f = @(t, c) [(1i/2)*c(1) + 1i*l*cos(d*t)*c(2);
    (-1i/2)*c(2) + 1i*l*cos(d*t)*c(1)];

[t, c] = ode78(f, tspan, c0);

P_g = abs(c(:, 1)).^2;
P_e = abs(c(:, 2)).^2;
switch ploteo
    case 'true'
        figure
        sgtitle('Método Ode78')
        plot(t, P_g, 'b', 'LineWidth', 1.5)
        hold on
        plot(t, P_e, 'r', 'LineWidth', 1.5)
        plot(t, P_e + P_g, 'g', 'LineWidth', 1.5)
        hold off
        grid on
        ylim([-0.5, 1.5])
        legend({'$P_g(\tau)$', '$P_e(\tau)$'},'Interpreter', 'latex')
        xlabel('$\tau$', 'Interpreter', 'latex');
        ylabel('P');

        figure
        sgtitle('Inversión de población Ode78')
        plot(t,P_g-P_e,LineWidth=1.5);
        grid on
        ylim([-1.5, 1.5])
    case 'false'
end
end