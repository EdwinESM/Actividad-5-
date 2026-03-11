%%%%%%%%%%%%%%%%%%%%% Robot 1 GDL %%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Robot 2 GDL
clear all; 
close all; 
clc;

tic

% Declaración de variables simbólicas
syms th1(t) th2(t) t g
syms m1 m2 Ixx1 Iyy1 Izz1 Ixx2 Iyy2 Izz2 
syms l1 l2 lc1 lc2

% Coordenadas y Velocidades
Q = [th1; th2];
Qp = diff(Q, t);
RP = [0, 0]; % Dos juntas rotacionales
GDL = size(RP,2);

% Cinemática: Posiciones y Rotaciones Locales
% Eslabón 1
P(:,:,1)= [l1*cos(th1); l1*sin(th1); 0];
R(:,:,1)= [cos(th1) -sin(th1) 0; sin(th1) cos(th1) 0; 0 0 1];
% Eslabón 2
P(:,:,2)= [l2*cos(th2); l2*sin(th2); 0];
R(:,:,2)= [cos(th2) -sin(th2) 0; sin(th2) cos(th2) 0; 0 0 1];

% Matrices de Transformación Homogénea (Bucle Universal)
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

% Jacobianos y Energías (Cálculo por Eslabón)
K_Total = 0;
U_Total = 0;

for i = 1:GDL
    % Jacobiano para el centro de masa del eslabón i
    Jv = sym(zeros(3, GDL));
    Jw = sym(zeros(3, GDL));
    
    % Posición del centro de masa (Pcm)
    if i == 1
        Pcm = [lc1*cos(th1); lc1*sin(th1); 0];
    else
        Pcm = simplify(PO(:,:,i-1) + RO(:,:,i-1)*[lc2*cos(th2); lc2*sin(th2); 0]);
    end

    % Columnas del Jacobiano
    for j = 1:i
        if j == 1
            z_prev = [0;0;1]; p_prev = [0;0;0];
        else
            z_prev = RO(:,3,j-1); p_prev = PO(:,:,j-1);
        end
        Jv(:,j) = cross(z_prev, Pcm - p_prev);
        Jw(:,j) = z_prev;
    end
    
    v = Jv * Qp;
    w = Jw * Qp;
    
    % Energía Cinética y Potencial
    Ii = eval(['[Ixx' num2str(i) ' 0 0; 0 Iyy' num2str(i) ' 0; 0 0 Izz' num2str(i) ']']);
    mi = eval(['m' num2str(i)]);
    
    Ki = simplify( (1/2)*mi*(v'*v) + (1/2)*w'*(Ii*w) );
    Ui = mi * g * Pcm(2); % Altura en Y
    
    K_Total = K_Total + Ki;
    U_Total = U_Total + Ui;
end

% Resultado Final
Lagrangiano = simplify(K_Total - U_Total);
disp('Lagrangiano Final (2 GDL):'); %[output:5bcc8b60]
pretty(Lagrangiano) %[output:43edf397]
toc %[output:3bcfd2c4]

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"onright"}
%---
%[output:5bcc8b60]
%   data: {"dataType":"text","outputData":{"text":"Lagrangiano Final (2 GDL):\n","truncated":false}}
%---
%[output:43edf397]
%   data: {"dataType":"text","outputData":{"text":"\/ #1 + #3 - g m2 (lc2 cos(#2) + l1 cos(th1(2))) + #4 - g lc1 m1 cos(th1(2)) \\\n|                                                                           |\n| #1 + #3 - g m2 (lc2 sin(#2) + l1 sin(th1(2))) + #4 - g lc1 m1 sin(th1(2)) |\n|                                                                           |\n\\                                #1 + #3 + #4                               \/\n\nwhere\n\n          |  d        | 2         ______                2\n          | -- th1(t) |   (m1 cos(th1(t) - th1(t)) |lc1|  + Izz1)\n          | dt        |\n   #1 == --------------------------------------------------------\n                                     2\n\n   #2 == th1(2) + th2(2)\n\n            \/              ___       ______  __               ___  \/                                 d                       d        \\                ___       ______  __               ___  \/                                 d                       d        \\ \\\n         m2 | (#8 (cos(#5) lc2 + cos(th1(t)) l1) + #7 cos(#5) lc2) | (l1 cos(th1(t)) + lc2 cos(#6)) -- th1(t) + lc2 cos(#6) -- th2(t) | + (#8 (sin(#5) lc2 + sin(th1(t)) l1) + #7 sin(#5) lc2) | (l1 sin(th1(t)) + lc2 sin(#6)) -- th1(t) + lc2 sin(#6) -- th2(t) | |\n            \\                                                      \\                                dt                      dt        \/                                                        \\                                dt                      dt        \/ \/\n   #3 == ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------\n                                                                                                                                       2\n\n              \/ #8   #7 \\ \/  d           d        \\\n   #4 == Izz2 | -- + -- | | -- th1(t) + -- th2(t) |\n              \\  2    2 \/ \\ dt          dt        \/\n\n         ______   ______\n   #5 == th1(t) + th2(t)\n\n   #6 == th1(t) + th2(t)\n\n         _________\n          d\n   #7 == -- th2(t)\n         dt\n\n         _________\n          d\n   #8 == -- th1(t)\n         dt\n\n\n","truncated":false}}
%---
%[output:3bcfd2c4]
%   data: {"dataType":"text","outputData":{"text":"Elapsed time is 8.895824 seconds.\n","truncated":false}}
%---
