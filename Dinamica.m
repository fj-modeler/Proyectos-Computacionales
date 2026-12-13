N=3;
%Datos
mp=1.99e-23;
Mg=2.65e-23;
m = [mp, Mg, mp];
k=[0,800,800,800,0];
x0=[0,0,0];
v0=[1,1,-1];
%Matriz de masas
M=diag(m);
K=zeros(N);
for i = 1:N-1
    ki = k(i+1);
    K(i,i) = K(i,i) + ki;
    K(i+1,i+1) = K(i+1,i+1) + ki;
    K(i,i+1) = -ki;
    K(i+1,i) = -ki;
end
%Cálculo de autovectores y autofrecuencias y normalización
[autovec,d]=eig(K,M);
w=sqrt(diag(d));
for i = 1:length(w)
    autovec(:,i) = autovec(:,i)/sqrt(autovec(:,i)'*M*autovec(:,i));
end
%Cálculo de x(t)
dt=1e-15;
t = 0:dt:5*1e-12;
% Coordenadas iniciales
for i = 1:N
    q0(i) = autovec(:,i)'*M*x0';
    qv0(i) = autovec(:,i)'*M*v0';
end
% Amplitud y fase
C = sqrt(q0.^2 + (qv0.^2)./(w.^2));
phi = atan(-qv0./(w.*q0));
C(1) = 0;
phi(1) = 0;
x = zeros(N, length(t));
for i = 2:N
    x = x + autovec(:,i) * (C(i)*cos(w(i)*t + phi(i)));
end
for i=1:N
    plot(t, x(i,:),LineWidth=2)
    xlabel('t')
    ylabel('x_1(t)')
    grid on
    hold on
end
legend('Masa pequeña 1','Masa Grande','Masa pequeña 2')
v = diff(x,1,2)/dt;
v = [v(:,1), v];
T = 0.5 * m(:).* (v.^2); % energía cinética de cada masa
T_total = sum(0.5 * m(:) .* v.^2, 1);
V = zeros(N, length(t));
V_total=zeros(N,1);
for i = 1:N-1
    ki = k(i+1);
    dx = x(i+1,:) - x(i,:);
    V(i,:) = V(i,:) + 0.5*ki*dx.^2;
    V(i+1,:) = V(i+1,:) + 0.5*ki*dx.^2;
    V_total = V_total + 0.5 * ki * dx.^2;
end
E=T+V;
figure
hold on
plot(t, E(1,:), 'r', t, E(2,:), 'g', t, E(3,:), 'b', 'LineWidth', 2);
xlabel('t');
ylabel('Energía [J]');
grid on;
title('Energía de cada masa en el tiempo');
E_total = V_total+T_total;
plot(t, E_total, 'k', 'LineWidth', 2);
legend('Masa pequeña 1','Masa Grande','Masa pequeña 2','Total');

