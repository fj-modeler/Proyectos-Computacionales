a=1;
b=2;
V0=50;
dx=0.1;
dy=0.1;
%%1
function [V,n]=potencial(a,b,V0,dx,dy)
    V=0;
    i=0;
    x=0:dx:a;
    y=0:dy:b;
    [X,Y]=meshgrid(x,y);
    while true
        i=i+1;
        n=2*i-1;
        Mn=4*V0/(n*pi*sinh(n*pi*b/a));
        Va=V;
        V=V+Mn*sin(n*pi*X/a).*sinh(n*pi*Y/a);
        if i>1
            er=norm(V-Va)./norm(Va);
            if er<0.01
                break
            end
        end
    end
end

[V,n]=potencial(a,b,V0,dx,dy);

%%2
function [V,e]=laplaciano(dx,dy,a,b,V0,Vt,iter)
    x=0:dx:a;
    y=0:dy:b;
    V=zeros(length(y),length(x));
    V(end ,:)=V0*ones(1,length(x));
    for q=1:iter
        for j=2:length(x)-1
            for i=2:length(y)-1
                V(i,j)=(V(i-1,j)+V(i,j-1)+V(i+1,j)+V(i,j+1))/4;
            end
        end
        e(q)=norm(Vt-V)./norm(Vt);
    end
end

iter=100;
[Vn,e]=laplaciano(dx,dy,a,b,V0,V,iter);

figure
plot(1:iter,e,LineWidth=1.5,color='r');
title('Error')
ylabel('Error')
zlabel('Iteraciones')
grid on

%%3
x=0:dx:a;
y=0:dy:b;
figure
[X, Y] = meshgrid(x, y);
surf(X, Y, Vn)
xlabel('x')
ylabel('y')
zlabel('V')
title('Potencial numérico V(x,y)')

figure
surf(X, Y, V)
xlabel('x')
ylabel('y')
zlabel('V')
title('Potencial teórico V(x,y)')