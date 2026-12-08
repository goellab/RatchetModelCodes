%% Plots the diary data of both patients, using the parameter sets obtained through LHS

beep off;

P1 = [0.048468, 5.9072, 0.75313, 3.0236, 1.5285];
P2 = [0.046942, 5.9573, 0.89222, 2.7743, 1.6965];
P3 = [0.038165, 5.4055, 0.98995, 3.1267, 1.5968];
P4 = [0.041641, 5.2893, 0.91114, 2.6006, 1.6234];

tau=0.19;
P = [P1;P2;P3;P4]; 
ls= {'--', '-.', ':', '-'}; 
lbl = {'<24h','24-48h','48-72h','>72h'};
[ts1, ys1] = Bkr_longitudinalP1(P1,P2,P3,P4);
ts1 = ts1/(tau*24);
[ts2, ys2] = Bkr_longitudinalP2a_check(P1,P2,P3,P4);
ts2 = ts2/(tau*24);
[ts3, ys3] = Bkr_longitudinalP2b_check(P1,P2,P3,P4);
ts3 = ts3/(tau*24);
sz=20;
col='k';

n=3;
figure;
set(gcf, 'Position', [100 100 1600 450])
plot(ts1, ys1(:,1), col, 'LineWidth', 2)
ylabel("$p$", "Interpreter", "latex")
text(2, 0.8, "$\textcircled{3}$", "FontSize", sz, "Interpreter", "latex")
text(83, 0.75, "$\textcircled{4}$", "FontSize", sz, "Interpreter", "latex")
text(235.5, 0.88, "$\textcircled{2}$", "FontSize", sz, "Interpreter", "latex")
text(264.5, 0.68, "$\textcircled{1}$", "FontSize", sz, "Interpreter", "latex")
%t1=title("Panel 1");
%t1.Position(2)=1.02;
%t1.Position(1)= t1.Position(1)-15;
set(gca, fontsize=20) 
lgd=legend("Patient 1");
lgd.FontSize=15;
lgd.Location='best';
xlim([0 275])
ylim([0 1])
draw_bracket(gca, 17, 34, 1.02, 1, sz);
draw_bracket(gca, 142, 211, 1.02, 2, sz);
pos = gca().Position;
pos(4) = 1.2*pos(4);



figure;
set(gcf, 'Position', [100 100 1600 450])
plot(ts2, ys2(:,1), col, 'LineWidth', 2)
ylabel("$p$", "Interpreter", "latex")
xlim([0 152])
%t2=title("Panel 2A");
%t2.Position(2)=1.02;
text(16, 0.8, "$\textcircled{1}$", "FontSize", sz, "Interpreter", "latex")
text(21.5, 0.8, "$\textcircled{3}$", "FontSize", sz, "Interpreter", "latex")
text(38, 0.92, "$\textcircled{2}$", "FontSize", sz, "Interpreter", "latex")
text(124, 0.78, "$\textcircled{1}$", "FontSize", sz, "Interpreter", "latex")
set(gca, fontsize=20)
lgd=legend("Patient 2: part 1");
lgd.FontSize=15;
lgd.Location='best';
lgd.Position(2)=0.8;
draw_bracket(gca, 2.4, 11, 1.02, 2, sz);
draw_bracket(gca, 26.5, 34, 1.02, 1, sz);
draw_bracket(gca, 47, 64, 1.02, 1, sz);
draw_bracket(gca, 70.5, 117.5, 1.02, 2, sz);
draw_bracket(gca, 136, 148, 1.02, 2, sz);
pos = gca().Position;
pos(4) = 1.2*pos(4);


figure;
set(gcf, 'Position', [100 100 1600 450])
plot(ts3, ys3(:,1), col, 'LineWidth', 2)
xlabel("time (days)");
ylabel("$p$", "Interpreter", "latex")
text(39, 0.78, "$\textcircled{1}$", "FontSize", sz, "Interpreter", "latex")
text(51, 0.78, "$\textcircled{3}$", "FontSize", sz, "Interpreter", "latex")
text(82.5, 0.9, "$\textcircled{2}$", "FontSize", sz, "Interpreter", "latex")
text(132, 0.8, "$\textcircled{1}$", "FontSize", sz, "Interpreter", "latex")
xlim([0 600])
xticks([0 200 400 600])
xticklabels([334 534 734 934])
%t3=title("Panel 2B");
%t3.Position(2)=1.02;
set(gca, fontsize=20)
lgd=legend("Patient 2: part 2");
lgd.FontSize=15;
lgd.Location='best';
lgd.Position(2)=0.8;
draw_bracket(gca, 2.45, 32.15, 1.02, 2, sz);
draw_bracket(gca, 63.2, 78.5, 1.02, 1, sz);
draw_bracket(gca, 90.7, 105.3, 1.02, 1, sz);
draw_bracket(gca, 108.7, 123.3, 1.02, 2, sz);
draw_bracket(gca, 158.7, 271.4, 1.02, 2, sz);
draw_bracket(gca, 275.7, 540.3, 1.02, 1, sz);
pos = gca().Position;
pos(4) = 1.2*pos(4);


function [ts, ys] = Bkr_longitudinalP1(p1, p2,p3, p4)

    p_init = 1e-3; 
    a_init = 1e-3;
    T = 1254; 
    tspan = linspace(0, T, T * 10); 

    options = odeset('RelTol', 1e-8, 'AbsTol', 1e-10);


    function dydt = Bode(t, y, pars)
        alp1 = pars(1); 
        alp2 = pars(2); 
        alp3 = pars(3); 
        alp4 = pars(4); 
        gam = pars(5);
        
        p = y(1);
        a = y(2);
        dpdt = -gam * p + (alp1 + alp2 * p^2 / (1 + p^2)) / (1 + a^2);
        dadt = -a + alp4 * p^2 / (alp3^2 + p^2);
        dydt = [dpdt; dadt];
    end

    perturbation_value1=0.3;
    perturbation_time1 = 0.0109*T;
    [tspan_before, y_before] = ode45(@(t, y) Bode(t, y, p3), tspan(tspan <= perturbation_time1), [p_init; a_init], options);
    y_before(end, 1) = y_before(end, 1) + perturbation_value1;

    % March 8th, 2024: 3D
    perturbation_time2 = 0.065*T;
    [tspan_after, y_after] = ode45(@(t, y) Bode(t, y, p3), tspan(tspan >= perturbation_time1 & tspan < perturbation_time2), y_before(end, :), options);
    y_after(end, 1) = y_after(end, 1) + perturbation_value1;


    % March 18th, 2024: 1D
    perturbation_time3 = 0.12*T;
    [tspan_after2, y_after2] = ode45(@(t, y) Bode(t, y, p1), tspan(tspan >= perturbation_time2 & tspan < perturbation_time3), y_after(end, :), options);
    y_after2(end, 1) = y_after2(end, 1) + perturbation_value1;


    % April 2nd, 2024: 1D
    perturbation_time4 = 0.309*T;
    [tspan_after3, y_after3] = ode45(@(t, y) Bode(t, y, p1), tspan(tspan >= perturbation_time3 & tspan < perturbation_time4), y_after2(end, :), options);
    y_after3(end, 1) = y_after3(end, 1) + perturbation_value1;

    % May 24th,2024: 4D
    perturbation_time5 = 0.52*T;
    [tspan_after4, y_after4] = ode45(@(t, y) Bode(t, y, p4), tspan(tspan >= perturbation_time4 & tspan < perturbation_time5), y_after3(end, :), options);
    y_after4(end, 1) = y_after4(end, 1) + perturbation_value1;

    % July 21,2024: 2D
    perturbation_time6 = 0.76*T;
    [tspan_after5, y_after5] = ode45(@(t, y) Bode(t, y, p2), tspan(tspan >= perturbation_time5 & tspan < perturbation_time6), y_after4(end, :), options);
    y_after5(end, 1) = y_after5(end, 1) + perturbation_value1;

    % September 26th, 2024 : 2D
    perturbation_time7 = 0.854*T;
    [tspan_after6, y_after6] = ode45(@(t, y) Bode(t, y, p2), tspan(tspan >= perturbation_time6 & tspan < perturbation_time7), y_after5(end, :), options);
    y_after6(end, 1) = y_after6(end, 1) + perturbation_value1;

    % Oct 21st, 2024 : 2D
    perturbation_time8 = 0.985*T;
    [tspan_after7, y_after7] = ode45(@(t, y) Bode(t, y, p2), tspan(tspan >= perturbation_time7 & tspan < perturbation_time8), y_after6(end, :), options);
    y_after7(end, 1) = y_after7(end, 1) + perturbation_value1;

    % Nov 26th, 2024 :1D
    perturbation_time9 = 1*T;
    [tspan_after8, y_after8] = ode45(@(t, y) Bode(t, y, p1), tspan(tspan >= perturbation_time8 & tspan < perturbation_time9), y_after7(end, :), options);
    
    ts = [tspan_before; tspan_after; tspan_after2; tspan_after3; tspan_after4; tspan_after5; tspan_after6; tspan_after7; tspan_after8];
    ys = [y_before; y_after; y_after2; y_after3; y_after4; y_after5; y_after6; y_after7; y_after8];

end



% Lets do 151 days: Oct 2022-Feb 2023

function [ts, ys] = Bkr_longitudinalP2a_check(p1, p2, p3,p4)
    p_init = 1e-3; 
    a_init = 1e-3;
    T = 689; 
    tspan = linspace(0, T, T * 10); 

    options = odeset('RelTol', 1e-8, 'AbsTol', 1e-10);

    function dydt = Bode(t, y, pars)
        alp1 = pars(1); 
        alp2 = pars(2); 
        alp3 = pars(3); 
        alp4 = pars(4); 
        gam = pars(5);
        
        p = y(1);
        a = y(2);
        dpdt = -gam * p + (alp1 + alp2 * p^2 / (1 + p^2)) / (1 + a^2);
        dadt = -a + alp4 * p^2 / (alp3^2 + p^2);
        dydt = [dpdt; dadt];
    end

    perturbation_value1 = 0.3;


    perturbation_time1 = 0.0132*T;
    [tspan_before, y_before] = ode45(@(t, y) Bode(t, y, p2), tspan(tspan <= perturbation_time1), [p_init; a_init], options);
    y_before(:,1) = y_before(end, 1); y_before(:,2) = y_before(end,2);
    y_before(end, 1) = y_before(end, 1) + perturbation_value1;

    % 02/10/2022: 2D
    perturbation_time2 = 0.0463*T;
    [tspan_after, y_after] = ode45(@(t, y) Bode(t, y, p2), tspan(tspan >= perturbation_time1 & tspan < perturbation_time2), y_before(end, :), options);
    y_after(end, 1) = y_after(end, 1) + perturbation_value1;
    
    % 07/10/2022: 2D
    perturbation_time3 = 0.0662*T;
    [tspan_after2, y_after2] = ode45(@(t, y) Bode(t, y, p2), tspan(tspan >= perturbation_time2 & tspan < perturbation_time3), y_after(end, :), options);
    y_after2(end, 1) = y_after2(end, 1) + perturbation_value1;
    
    % 10/10/2022 : 2D
    perturbation_time4 = 0.1125*T;
    [tspan_after3, y_after3] = ode45(@(t, y) Bode(t, y, p2), tspan(tspan >= perturbation_time3 & tspan < perturbation_time4), y_after2(end, :), options);
    y_after3(end, 1) = y_after3(end, 1) + perturbation_value1;
    
    % 17/10/2022: 1D
    perturbation_time5 = 0.146*T;
    [tspan_after4, y_after4] = ode45(@(t, y) Bode(t, y, p1), tspan(tspan >= perturbation_time4 & tspan < perturbation_time5), y_after3(end, :), options);
    y_after4(end, 1) = y_after4(end, 1) + perturbation_value1;
    
    % 22/10/2022: 3D
    perturbation_time6 = 0.1788*T; 
    [tspan_after5, y_after5] = ode45(@(t, y) Bode(t, y, p3), tspan(tspan >= perturbation_time5 & tspan < perturbation_time6), y_after4(end, :), options);
    y_after5(end, 1) = y_after5(end, 1) + perturbation_value1;
    
    % 27/10/2022: 1D
    perturbation_time7 = 0.192*T;
    [tspan_after6, y_after6] = ode45(@(t, y) Bode(t, y, p1), tspan(tspan >= perturbation_time6 & tspan < perturbation_time7), y_after5(end, :), options);
    y_after6(end, 1) = y_after6(end, 1) + perturbation_value1;
    
    % 29/10/2022: 1D
    perturbation_time8 =  0.2185*T;  
    [tspan_after7, y_after7] = ode45(@(t, y) Bode(t, y, p1), tspan(tspan >= perturbation_time7 & tspan < perturbation_time8), y_after6(end, :), options);
    y_after7(end, 1) = y_after7(end, 1) + perturbation_value1;
      
    % 02/11/2022: 2D
    perturbation_time9 =0.258*T;
    [tspan_after8, y_after8] = ode45(@(t, y) Bode(t, y, p1), tspan(tspan >= perturbation_time8 & tspan < perturbation_time9), y_after7(end, :), options);
    y_after8(end, 1) = y_after8(end, 1) + perturbation_value1;

    % 08/11/2022: 1D
    perturbation_time10 = 0.311*T;
    [tspan_after9, y_after9] = ode45(@(t, y) Bode(t, y, p2), tspan(tspan >= perturbation_time9 & tspan < perturbation_time10), y_after8(end, :), options);
    y_after9(end, 1) = y_after9(end, 1) + perturbation_value1;
    
    % 16/11/2022: 1D
     perturbation_time11 = 0.417*T;
    [tspan_after10, y_after10] = ode45(@(t, y) Bode(t, y, p1), tspan(tspan >= perturbation_time10 & tspan < perturbation_time11), y_after9(end, :), options);
    y_after10(end, 1) = y_after10(end, 1) + perturbation_value1;
   

    % 02/12/2022: 2D
    perturbation_time12 = 0.47*T;
    [tspan_after11, y_after11] = ode45(@(t, y) Bode(t, y, p1), tspan(tspan >= perturbation_time11 & tspan < perturbation_time12), y_after10(end, :), options);
    y_after11(end, 1) = y_after11(end, 1) + perturbation_value1;


    % 10/12/2022:2D
    perturbation_time13 = 0.609*T;
    [tspan_after12, y_after12] = ode45(@(t, y) Bode(t, y, p2), tspan(tspan >= perturbation_time12 & tspan < perturbation_time13), y_after11(end, :), options);
    y_after12(end, 1) = y_after12(end, 1) + perturbation_value1;
    

    % 31/12/2022:2D
    perturbation_time14 = 0.774*T; 
    [tspan_after13, y_after13] = ode45(@(t, y) Bode(t, y, p2), tspan(tspan >= perturbation_time13 & tspan < perturbation_time14), y_after12(end, :), options);
    y_after13(end, 1) = y_after13(end, 1) + perturbation_value1;


    % 25/01/2023: 1D
    perturbation_time15= 0.841*T;
    
    [tspan_after14, y_after14] = ode45(@(t, y) Bode(t, y, p2), tspan(tspan >= perturbation_time14 & tspan < perturbation_time15), y_after13(end, :), options);
    y_after14(end, 1) = y_after14(end, 1) + perturbation_value1;


    % 04/02/2023: 2D
    perturbation_time16= 0.90*T; 
    [tspan_after15, y_after15] = ode45(@(t, y) Bode(t, y, p1), tspan(tspan >= perturbation_time15 & tspan < perturbation_time16), y_after14(end, :), options);
    y_after15(end, 1) = y_after15(end, 1) + perturbation_value1;
    

    % 14/02/2023: 2D
    perturbation_time17= 0.9735*T; 
    [tspan_after16, y_after16] = ode45(@(t, y) Bode(t, y, p2), tspan(tspan >= perturbation_time16 & tspan < perturbation_time17), y_after15(end, :), options);
    y_after16(end, 1) = y_after16(end, 1) + perturbation_value1;
    

    % 24/02/2023: 2D
    perturbation_time18= 1*T;
    [tspan_after17, y_after17] = ode45(@(t, y) Bode(t, y, p2), tspan(tspan >= perturbation_time17 & tspan < perturbation_time18), y_after16(end, :), options);


    ts = [tspan_before; tspan_after; tspan_after2; tspan_after3; tspan_after4; tspan_after5; tspan_after6;
     tspan_after7; tspan_after8; tspan_after9; tspan_after10;tspan_after11;tspan_after12;tspan_after13;
     tspan_after14;tspan_after15;tspan_after16;tspan_after17];
    
    ys = [y_before; y_after; y_after2; y_after3; y_after4; y_after5; y_after6; y_after7; y_after8; y_after9;y_after10;
    y_after11;y_after12;y_after13;y_after14;y_after15;y_after16;y_after17];

end


%% Lets do 608 days September 2023-April 2025

function [ts, ys] = Bkr_longitudinalP2b_check(p1, p2, p3, p4)
    p_init = 1e-3; 
    a_init = 1e-3;
    T = 2773; 
    tspan = linspace(0, T, T * 10); 

    options = odeset('RelTol', 1e-8, 'AbsTol', 1e-10);

    function dydt = Bode(t, y, pars)
        alp1 = pars(1); 
        alp2 = pars(2); 
        alp3 = pars(3); 
        alp4 = pars(4); 
        gam = pars(5);
        
        p = y(1);
        a = y(2);
        dpdt = -gam * p + (alp1 + alp2 * p^2 / (1 + p^2)) / (1 + a^2);
        dadt = -a + alp4 * p^2 / (alp3^2 + p^2);
        dydt = [dpdt; dadt];
    end

    perturbation_value1 = 0.3;


    perturbation_time1 = 0.0098*T;
    [tspan_before, y_before] = ode45(@(t, y) Bode(t, y, p2), tspan(tspan <= perturbation_time1), [p_init; a_init], options);
    y_before(:,1) = y_before(end, 1); y_before(:,2) = y_before(end,2);
    y_before(end, 1) = y_before(end, 1) + perturbation_value1;

    % 06/09/2023: 2D
    perturbation_time2 = 0.023*T;
    [tspan_after, y_after] = ode45(@(t, y) Bode(t, y, p2), tspan(tspan >= perturbation_time1 & tspan < perturbation_time2), y_before(end, :), options);
    y_after(end, 1) = y_after(end, 1) + perturbation_value1;
    
    % 14/09/2023: 2D
    perturbation_time3 = 0.052*T;
    [tspan_after2, y_after2] = ode45(@(t, y) Bode(t, y, p2), tspan(tspan >= perturbation_time2 & tspan < perturbation_time3), y_after(end, :), options);
    y_after2(end, 1) = y_after2(end, 1) + perturbation_value1;
    
    % 2/10/2023: 2D
    perturbation_time4 = 0.075*T;
    [tspan_after3, y_after3] = ode45(@(t, y) Bode(t, y, p2), tspan(tspan >= perturbation_time3 & tspan < perturbation_time4), y_after2(end, :), options);
    y_after3(end, 1) = y_after3(end, 1) + perturbation_value1;
    
    % 16/10/2023: 2D
    perturbation_time5 = 0.0921*T;
    [tspan_after4, y_after4] = ode45(@(t, y) Bode(t, y, p1), tspan(tspan >= perturbation_time4 & tspan < perturbation_time5), y_after3(end, :), options);
    y_after4(end, 1) = y_after4(end, 1) + perturbation_value1;
    
    % 26/10/2023: 3D
    perturbation_time6 = 0.10855*T; 
    [tspan_after5, y_after5] = ode45(@(t, y) Bode(t, y, p3), tspan(tspan >= perturbation_time5 & tspan < perturbation_time6), y_after4(end, :), options);
    y_after5(end, 1) = y_after5(end, 1) + perturbation_value1;
    
    % 5/11/2023: 1D
    perturbation_time7 = 0.1134*T;
    [tspan_after6, y_after6] = ode45(@(t, y) Bode(t, y, p1), tspan(tspan >= perturbation_time6 & tspan < perturbation_time7), y_after5(end, :), options);
    y_after6(end, 1) = y_after6(end, 1) + perturbation_value1;
    
    % 8/11/2023: 1D
    perturbation_time8 =  0.1282*T;  
    [tspan_after7, y_after7] = ode45(@(t, y) Bode(t, y, p1), tspan(tspan >= perturbation_time7 & tspan < perturbation_time8), y_after6(end, :), options);
    y_after7(end, 1) = y_after7(end, 1) + perturbation_value1;
      
    % 17/11/2023: 1D
    perturbation_time9 =0.143*T;
    [tspan_after8, y_after8] = ode45(@(t, y) Bode(t, y, p1), tspan(tspan >= perturbation_time8 & tspan < perturbation_time9), y_after7(end, :), options);
    y_after8(end, 1) = y_after8(end, 1) + perturbation_value1;

    % 26/11/2023: 2D
    perturbation_time10 = 0.1496*T;
    [tspan_after9, y_after9] = ode45(@(t, y) Bode(t, y, p2), tspan(tspan >= perturbation_time9 & tspan < perturbation_time10), y_after8(end, :), options);
    y_after9(end, 1) = y_after9(end, 1) + perturbation_value1;
    
    % 30/11/2023: 1D
     perturbation_time11 = 0.1792*T;
    [tspan_after10, y_after10] = ode45(@(t, y) Bode(t, y, p1), tspan(tspan >= perturbation_time10 & tspan < perturbation_time11), y_after9(end, :), options);
    y_after10(end, 1) = y_after10(end, 1) + perturbation_value1;
   

    % 18/12/2023: 1D
    perturbation_time12 = 0.1825*T;
    [tspan_after11, y_after11] = ode45(@(t, y) Bode(t, y, p1), tspan(tspan >= perturbation_time11 & tspan < perturbation_time12), y_after10(end, :), options);
    y_after11(end, 1) = y_after11(end, 1) + perturbation_value1;


    % 20/12/2023: 2D
    perturbation_time13 = 0.1973*T;
    [tspan_after12, y_after12] = ode45(@(t, y) Bode(t, y, p2), tspan(tspan >= perturbation_time12 & tspan < perturbation_time13), y_after11(end, :), options);
    y_after12(end, 1) = y_after12(end, 1) + perturbation_value1;
    

    % 29/12/2023: 2D
    perturbation_time14 = 0.2056*T; 
    [tspan_after13, y_after13] = ode45(@(t, y) Bode(t, y, p2), tspan(tspan >= perturbation_time13 & tspan < perturbation_time14), y_after12(end, :), options);
    y_after13(end, 1) = y_after13(end, 1) + perturbation_value1;


    % 03/01/24: 2D
    perturbation_time15= 0.2253*T;
    [tspan_after14, y_after14] = ode45(@(t, y) Bode(t, y, p2), tspan(tspan >= perturbation_time14 & tspan < perturbation_time15), y_after13(end, :), options);
    y_after14(end, 1) = y_after14(end, 1) + perturbation_value1;


    % 15/01/24: 1D
    perturbation_time16= 0.2615*T; 
    [tspan_after15, y_after15] = ode45(@(t, y) Bode(t, y, p1), tspan(tspan >= perturbation_time15 & tspan < perturbation_time16), y_after14(end, :), options);
    y_after15(end, 1) = y_after15(end, 1) + perturbation_value1;
    

    % 06/02/24: 2D
    perturbation_time17= 0.398*T; 
    [tspan_after16, y_after16] = ode45(@(t, y) Bode(t, y, p2), tspan(tspan >= perturbation_time16 & tspan < perturbation_time17), y_after15(end, :), options);
    y_after16(end, 1) = y_after16(end, 1) + perturbation_value1;
    

    % 29/04/24: 2D
    perturbation_time18= 0.442*T;
    [tspan_after17, y_after17] = ode45(@(t, y) Bode(t, y, p2), tspan(tspan >= perturbation_time17 & tspan < perturbation_time18), y_after16(end, :), options);
    y_after17(end, 1) = y_after17(end, 1) + perturbation_value1;
    
    
    % 26/05/2024: 2D
    perturbation_time19= 0.45*T;
    [tspan_after18, y_after18] = ode45(@(t, y) Bode(t, y, p2), tspan(tspan >= perturbation_time18 & tspan < perturbation_time19), y_after17(end, :), options);
    y_after18(end, 1) = y_after18(end, 1) + perturbation_value1;
    
    
    % 31/05/2024: 2D
    perturbation_time20= 0.454*T;
    [tspan_after19, y_after19] = ode45(@(t, y) Bode(t, y, p2), tspan(tspan >= perturbation_time19 & tspan < perturbation_time20), y_after18(end, :), options);
    y_after19(end, 1) = y_after19(end, 1) + perturbation_value1;
   
   
    % 02/06/2024: 1D 307
    perturbation_time21= 0.858*T;
    [tspan_after20, y_after20] = ode45(@(t, y) Bode(t, y, p1), tspan(tspan >= perturbation_time20 & tspan < perturbation_time21), y_after19(end, :), options);
    y_after20(end, 1) = y_after20(end, 1) + perturbation_value1;
   
   
    % 03/02/2025: 1D 
    perturbation_time22= 0.8733*T;
    [tspan_after21, y_after21] = ode45(@(t, y) Bode(t, y, p1), tspan(tspan >= perturbation_time21 & tspan < perturbation_time22), y_after20(end, :), options);
    y_after21(end, 1) = y_after21(end, 1) + perturbation_value1;
    
    
    % 12/02/2025: 1D
    perturbation_time23= 0.884*T;
    [tspan_after22, y_after22] = ode45(@(t, y) Bode(t, y, p1), tspan(tspan >= perturbation_time22 & tspan < perturbation_time23), y_after21(end, :), options);
    y_after22(end, 1) = y_after22(end, 1) + perturbation_value1;
    
    
    % 19/02/2025: 1D
    perturbation_time24= 0.995*T;
    [tspan_after23, y_after23] = ode45(@(t, y) Bode(t, y, p1), tspan(tspan >= perturbation_time23 & tspan < perturbation_time24), y_after22(end, :), options);
    y_after23(end, 1) = y_after23(end, 1) + perturbation_value1;
    
    % 27/04/2025: 2D
    perturbation_time25= 1*T;
    [tspan_after24, y_after24] = ode45(@(t, y) Bode(t, y, p2), tspan(tspan >= perturbation_time24 & tspan < perturbation_time25), y_after23(end, :), options);

   
    ts = [tspan_before; tspan_after; tspan_after2; tspan_after3; tspan_after4; tspan_after5; tspan_after6; tspan_after7; tspan_after8; tspan_after9; tspan_after10;
    tspan_after11;tspan_after12;tspan_after13;tspan_after14;tspan_after15;tspan_after16;tspan_after17;tspan_after18;tspan_after19;tspan_after20;
    tspan_after21;tspan_after22;tspan_after23;tspan_after24];
    
    ys = [y_before; y_after; y_after2; y_after3; y_after4; y_after5; y_after6; y_after7; y_after8; y_after9;y_after10;
    y_after11;y_after12;y_after13;y_after14;y_after15;y_after16;y_after17;y_after18;y_after19;y_after20;
    y_after21;y_after22;y_after23;y_after24];

end










function draw_bracket(ax, x_start, x_end, y_position, label, sz)

    xlim_ax = xlim(ax);
    ylim_ax = ylim(ax);

    x_range = xlim_ax(2) - xlim_ax(1);
    y_range = ylim_ax(2) - ylim_ax(1);

    x_start_norm = (x_start - xlim_ax(1)) / x_range;
    x_end_norm   = (x_end   - xlim_ax(1)) / x_range;
    y_norm       = (y_position - ylim_ax(1)) / y_range;

    pos = get(ax, 'Position');

    x1_fig = pos(1) + x_start_norm * pos(3);
    x2_fig = pos(1) + x_end_norm   * pos(3);
    y_fig  = pos(2) + y_norm       * pos(4);

    annotation('line', [x1_fig, x2_fig], [y_fig, y_fig], ...
        'LineWidth', 1.5, 'Color', 'k');


    tick_height = 0.002; 
    annotation('line', [x1_fig, x1_fig], [y_fig, y_fig - tick_height], ...
        'LineWidth', 1.5, 'Color', 'k');
    annotation('line', [x2_fig, x2_fig], [y_fig, y_fig - tick_height], ...
        'LineWidth', 1.5, 'Color', 'k');

    x_center_fig = (x1_fig + x2_fig) / 2;

    if isnumeric(label)
        label_str = num2str(label);
    else
        label_str = label;
    end
    label_width = 0.03 * (x2_fig - x1_fig); 
    annotation('textbox', [x_center_fig - label_width/2, y_fig + 0.01, label_width, 0.02], ...
    'String', ['\textcircled{' label_str '}'], ...
    'Interpreter', 'latex', ...
    'FontSize', sz, ...
    'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'middle', ...
    'EdgeColor', 'none');
end
