clear; close; clc

% Pendul dublu
RT = 1; % (real time 1, slow motion 0)
g = 9.80665;
L1 = 2.2; L2 = 1.3;
m1 = 1.2; m2 = 1.7;

% cond initiale
theta110 = 100; theta120 = -10;
theta210 = 100.01; theta220 = -9.99;
theta310 = 100.02; theta320 = -9.98;
theta110 = theta110 * pi/180;
theta210 = theta210 * pi/180;
theta310 = theta310 * pi/180;
theta120 = theta120 * pi/180;
theta220 = theta220 * pi/180;
theta320 = theta320 * pi/180;
OM110 = -30; OM120 = 10;
OM210 = -30; OM220 = 10;
OM310 = -30; OM320 = 10;
OM110 = OM110 *pi/180;
OM210 = OM210 *pi/180;
OM310 = OM310 *pi/180;
OM120 = OM120 *pi/180;
OM220 = OM220 *pi/180;
OM320 = OM320 *pi/180;

% T caract
omega1 = sqrt(g/L1); omega2 = sqrt(g/L2);
T1 = 2*pi*omega1; T2 = 2*pi*omega2;
T = max(T1, T2);

ti = 0; tf = 5*T; N = 20000; t = linspace(ti,tf,N); dt = t(2) - t(1);

%prealocare
theta11 = zeros(1,N); theta12 = zeros(1,N);
theta21 = zeros(1,N); theta22 = zeros(1,N);
theta31 = zeros(1,N); theta32 = zeros(1,N);
OM11 = zeros(1,N); OM12 = zeros(1,N);
OM21 = zeros(1,N); OM22 = zeros(1,N);
OM31 = zeros(1,N); OM32 = zeros(1,N);
theta11(1) = theta110; theta12(1) = theta120;
theta21(1) = theta210; theta22(1) = theta220;
theta31(1) = theta310; theta32(1) = theta320;
theta11(2) = theta110 + OM110 * dt; theta12(2) = theta120 + OM120 * dt;
theta21(2) = theta210 + OM210 * dt; theta22(2) = theta220 + OM220 * dt;
theta31(2) = theta310 + OM310 * dt; theta32(2) = theta320 + OM320 * dt;
OM11(1) = OM110; OM12(1) = OM120;
OM21(1) = OM210; OM22(1) = OM220;
OM31(1) = OM310; OM32(1) = OM320;

%notatii ajutatoare
miu = 1 + m1/m2;
r = L2/L1;
a11 = miu; a22 = r;
tic;
for i = 2:N-1
    aux = theta12(i) - theta11(i);
    a21 = cos(aux); a12 = a21 * r;
    OM11(i) = (theta11(i) - theta11(i - 1))/dt;
    OM12(i) = (theta12(i) - theta12(i - 1))/dt;
    b1 = r * OM12(i)^2 * sin(aux) - g/L1 * miu * sin(theta11(i));
    b2 = -OM11(i)^2 * sin(aux) - g/L1 * sin(theta12(i));
    A = [a11 a12;a21 a22]; B = [b1;b2];
    E = inv(A) * B;
    % rec ord II
    theta11(i + 1) = 2*theta11(i) - theta11(i - 1) + dt^2 * E(1);
    theta12(i + 1) = 2*theta12(i) - theta12(i - 1) + dt^2 * E(2);

    aux = theta22(i) - theta21(i);
    a21 = cos(aux); a12 = a21 * r;
    OM21(i) = (theta21(i) - theta21(i - 1))/dt;
    OM22(i) = (theta22(i) - theta22(i - 1))/dt;
    b1 = r * OM22(i)^2 * sin(aux) - g/L1 * miu * sin(theta21(i));
    b2 = -OM21(i)^2 * sin(aux) - g/L1 * sin(theta22(i));
    A = [a11 a12;a21 a22]; B = [b1;b2];
    E = inv(A) * B;
    % rec ord II
    theta21(i + 1) = 2*theta21(i) - theta21(i - 1) + dt^2 * E(1);
    theta22(i + 1) = 2*theta22(i) - theta22(i - 1) + dt^2 * E(2);

    aux = theta32(i) - theta31(i);
    a21 = cos(aux); a12 = a21 * r;
    OM31(i) = (theta31(i) - theta31(i - 1))/dt;
    OM32(i) = (theta32(i) - theta32(i - 1))/dt;
    b1 = r * OM32(i)^2 * sin(aux) - g/L1 * miu * sin(theta31(i));
    b2 = -OM31(i)^2 * sin(aux) - g/L1 * sin(theta32(i));
    A = [a11 a12;a21 a22]; B = [b1;b2];
    E = inv(A) * B;
    % rec ord II
    theta31(i + 1) = 2*theta31(i) - theta31(i - 1) + dt^2 * E(1);
    theta32(i + 1) = 2*theta32(i) - theta32(i - 1) + dt^2 * E(2);
end
toc;

x11 = L1 * sin(theta11); x12 = x11 + L2 * sin(theta12);
y11 = - L1 * cos(theta11); y12 = y11 - L2 * cos(theta12);

x21 = L1 * sin(theta21); x22 = x21 + L2 * sin(theta22);
y21 = - L1 * cos(theta21); y22 = y21 - L2 * cos(theta22);

x31 = L1 * sin(theta31); x32 = x31 + L2 * sin(theta32);
y31 = - L1 * cos(theta31); y32 = y31 - L2 * cos(theta32);

T1 = 1/2 * (m1 * L1^2 * OM11.^2 + m2 * (L1^2 * OM11.^2 + L2^2 * OM12.^2 + 2 * L1 * L2 * OM11 .* OM12 .* cos(theta12 - theta11)));
U1 = -g * ((m1 + m2) * L1 * cos(theta11) + m2 * L2 * cos(theta12));
H1 = T1 + U1;
T2 = 1/2 * (m1 * L1^2 * OM21.^2 + m2 * (L1^2 * OM21.^2 + L2^2 * OM22.^2 + 2 * L1 * L2 * OM21 .* OM22 .* cos(theta22 - theta21)));
U2 = -g * ((m1 + m2) * L1 * cos(theta21) + m2 * L2 * cos(theta22));
H2 = T2 + U2;
T3 = 1/2 * (m1 * L1^2 * OM31.^2 + m2 * (L1^2 * OM31.^2 + L2^2 * OM32.^2 + 2 * L1 * L2 * OM31 .* OM32 .* cos(theta32 - theta31)));
U3 = -g * ((m1 + m2) * L1 * cos(theta31) + m2 * L2 * cos(theta32));
H3 = T3 + U3;

figure(1);
Lmax = L1 + L2;
coef = 30;
rg1 = coef * m1^(1/3); rg2 = coef * m2^(1/3);
simt = 0; tic;
while simt<=tf
    j = abs(t - simt) == min(abs(t - simt));
    plot([0 x11(j) x12(j)], [0 y11(j) y12(j)], '-g', 'LineWidth', 3); hold on; %tije
    plot([0 x21(j) x22(j)], [0 y21(j) y22(j)], '-c', 'LineWidth', 3); hold on; %tije
    plot([0 x31(j) x32(j)], [0 y31(j) y32(j)], '-m', 'LineWidth', 3); hold on; %tije
    xlabel('x/m'); ylabel('y/m');
    plot(0, 0, '.k', 'MarkerSize', 10); % articulatie
    plot(x11(j), y11(j), '.r', 'MarkerSize', rg1);
    plot(x11(j), y11(j), '.k', 'MarkerSize', 10);
    plot(x12(j), y12(j), '.b', 'MarkerSize', rg2);

    plot(x21(j), y21(j), '.r', 'MarkerSize', rg1);
    plot(x21(j), y21(j), '.k', 'MarkerSize', 10);
    plot(x22(j), y22(j), '.b', 'MarkerSize', rg2);

    plot(x31(j), y31(j), '.r', 'MarkerSize', rg1);
    plot(x31(j), y31(j), '.k', 'MarkerSize', 10);
    plot(x32(j), y32(j), '.b', 'MarkerSize', rg2);
    axis([-Lmax Lmax -Lmax Lmax]); axis square;

    text(3/5 * Lmax, 2.5/5 * Lmax, ['E1 = ',num2str(round(H1(j))), ' J']);
    text(3/5 * Lmax, 3/5 * Lmax, ['E2 = ',num2str(round(H2(j))), ' J']);
    text(3/5 * Lmax, 3.5/5 * Lmax, ['E3 = ',num2str(round(H3(j))), ' J']);
    if RT == 1
        simt = toc;
        text(3/5 * Lmax, 4/5 * Lmax, ['t = ',num2str(round(t(j))), ' s']);
    else
        simt = simt + 1e-2;
        text(3/5 * Lmax, 4/5 * Lmax, ['t = ',num2str(round(t(j) * 100)), ' cs']);
    end
    pause(1e-6); hold off
end

