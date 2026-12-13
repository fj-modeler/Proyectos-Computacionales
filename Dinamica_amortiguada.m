N=3;
%% Datos
mp=1.673e-27;
Mg=2.656e-26;
m = [mp, Mg, mp];
k=[0,800,800,0];
x0=[0,7,0];
v0=[1,1,-1];
%% Matriz de masas
M=diag(m);
%% Matriz de rigidez
K=zeros(N);
for i = 1:N-1
    ki = k(i+1);
    K(i,i) = K(i,i) + ki;
    K(i+1,i+1) = K(i+1,i+1) + ki;
    K(i,i+1) = -ki;
    K(i+1,i) = -ki;
end
%% Autovectores y autofrecuencias
[autovec,d]=eig(K,M);
w=sqrt(diag(d));
% Normalización
for i = 1:N
    autovec(:,i) = autovec(:,i)/sqrt(autovec(:,i)'*M*autovec(:,i));
end
%% Amortiguamiento
zeta = [0, 0.02, 0.02];
wd = w .* sqrt(1 - zeta.^2); % frecuencias amortiguadas
%% Tiempo
dt=1e-18;
t = 0:dt:2e-13;
%% Coordenadas iniciales
q0 = zeros(N,1);
qv0 = zeros(N,1);
for i = 1:N
    q0(i) = autovec(:,i)'*M*x0';
    qv0(i) = autovec(:,i)'*M*v0';
end
%% Amplitud y fase
C = sqrt(q0.^2 + (qv0.^2)./(wd.^2));
phi = atan(-qv0./(wd.*q0));
C(1) = 0;
phi(1) = 0;
%% Respuesta temporal con amortiguamiento
x = zeros(N, length(t));
for i = 1:N
    x = x + autovec(:,i) .* ( C(i) * exp(-zeta(i)*w(i)*t) .* cos(wd(i)*t +phi(i)) );
end
%% Posiciones
figure;
hold on
for i=1:N
    plot(t, x(i,:), 'LineWidth',2)
end
xlabel('t')
ylabel('x(t)')
grid on
legend('Masa pequeña 1','Masa grande','Masa pequeña 2')
%% Velocidades
v = diff(x,1,2)/dt;
v = [v(:,1), v];
%% Energía cinética
T = 0.5 * m(:) .* (v.^2);
T_total = sum(T,1);
%% Energía potencial
V = zeros(N, length(t));
V_total = zeros(1,length(t));
for i = 1:N-1
    ki = k(i+1);
    dx = x(i+1,:) - x(i,:);
    V(i,:) = V(i,:) + 0.5*ki*dx.^2;
    V(i+1,:) = V(i+1,:) + 0.5*ki*dx.^2;
    V_total = V_total + 0.5*ki*dx.^2;
end
E = T + V;
E_total = T_total + V_total;
%% Energías
figure;
hold on
plot(t, E(1,:), 'r', 'LineWidth',2)
plot(t, E(2,:), 'g', 'LineWidth',2)
plot(t, E(3,:), 'b', 'LineWidth',2)
plot(t, E_total, 'k', 'LineWidth',2)
xlabel('t')
ylabel('Energía [J]')
grid on
title('Energía con amortiguamiento')
legend('Masa pequeña 1','Masa grande','Masa pequeña 2','Total')