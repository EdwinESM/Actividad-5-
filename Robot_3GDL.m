%%%%%%%%%%%%%%%%%%%%% Robot 3 GDL %%%%%%%%%%%%%%%%%%%%%%%%%%%%%
clear all; 
close all; 
clc;
tic

% Variables simbólicas
syms d1(t) d2(t) d3(t) t g
syms m1 m2 m3 Ixx1 Iyy1 Izz1 Ixx2 Iyy2 Izz2 Ixx3 Iyy3 Izz3
syms lc1 lc2 lc3 

% Coordenadas y Velocidades
Q = [d1; d2; d3];
Qp = diff(Q, t);
RP = [1, 1, 1]; 
GDL = size(RP,2);

% Cinemática Local
% Eslabon 1 se mueve en X
P(:,:,1) = [d1; 0; 0];
R(:,:,1) = eye(3); 

% Eslabon 2 se mueve en Y
P(:,:,2) = [0; d2; 0];
R(:,:,2) = eye(3);

% Eslabon 3 se mueve en Z
P(:,:,3) = [0; 0; d3];
R(:,:,3) = eye(3);

% Matrices Homogeneas Globales
Vector_Zeros = zeros(1, 3);
for i = 1:GDL
    A(:,:,i) = simplify([R(:,:,i) P(:,:,i); Vector_Zeros 1]);
    if i == 1
        T(:,:,i) = A(:,:,i);
    else
        T(:,:,i) = simplify(T(:,:,i-1) * A(:,:,i));
    end
    RO(:,:,i) = T(1:3,1:3,i);
    PO(:,:,i) = T(1:3,4,i);
end

% Calculo de Energias
K_Total = 0; U_Total = 0;

for i = 1:GDL
    Jv = sym(zeros(3, GDL));
    Jw = sym(zeros(3, GDL));
    
    % Jacobiano para juntas prismaticas 
    for k = 1:i
        if k == 1
            z_prev = [0;0;1]; 
        else
            z_prev = RO(:,3,k-1);
        end
        
        Jv(:,k) = z_prev; 
        Jw(:,k) = [0;0;0];
    end
    
    v = Jv * Qp;
    w = Jw * Qp; 
    
    mi = eval(['m' num2str(i)]);
    
    K_Total = K_Total + (1/2)*mi*(v'*v); 
    
    % Energía Potencial
    if i == 3
        U_Total = U_Total + mi * g * d3; 
    end
end

% Resultado Final
Lagrangiano = simplify(K_Total - U_Total);
disp('Lagrangiano Final (3 GDL Cartesiano):'); %[output:65aee155]
pretty(Lagrangiano) %[output:60b30e3e]
toc %[output:809d8699]


%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"onright"}
%---
%[output:65aee155]
%   data: {"dataType":"text","outputData":{"text":"Lagrangiano Final (3 GDL Cartesiano):\n","truncated":false}}
%---
%[output:60b30e3e]
%   data: {"dataType":"text","outputData":{"text":"                                                                                                           \/           ________ \\\n             \/  d          d       \\                       d            \/  d          d          d       \\ |            d       |\nm2 (#1 + #2) | -- d1(t) + -- d2(t) |                m1 #1 -- d1(t)   m3 | -- d1(t) + -- d2(t) + -- d3(t) | | #1 + #2 + -- d3(t) |\n             \\ dt         dt       \/                      dt            \\ dt         dt         dt       \/ \\           dt       \/\n------------------------------------ - g m3 d3(t) + -------------- + ------------------------------------------------------------\n                  2                                        2                                       2\n\nwhere\n\n         ________\n          d\n   #1 == -- d1(t)\n         dt\n\n         ________\n          d\n   #2 == -- d2(t)\n         dt\n\n\n","truncated":false}}
%---
%[output:809d8699]
%   data: {"dataType":"text","outputData":{"text":"Elapsed time is 3.694167 seconds.\n","truncated":false}}
%---
