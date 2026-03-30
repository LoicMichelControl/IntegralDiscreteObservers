    %=================================================================
    %=================================================================
    
    % "A Blended Approach to Observer Discretization"
    
    % Code associated to the work submitted to the CDC'26 conference
    
    % (c) [2026]  Nantes Université - Centrale Nantes - LS2N UMR 6004, Nantes
    % (c) [2026]  Quartz EA 7393, ENSEA, Cergy-Pontoise
    % Loïc MICHEL, Malek GHANES, Franck PLESTAN, Yannick AOUSTIN and Jean-Pierre BARBOT
    % All rights reserved under MIT license.
    
    %=================================================================
    %=================================================================

    % This file simulates the Semi-Implicit observer case.
    
    clear all
    close all
    warning off
    clc
        
    % Simulation settings
    
    TMax = 20; % Maximum simulation time (display over 10s)
    Deltah = 1e-5;  % Time-step
    
    x1_n = 0.1;
    x2_n = 2;
    
    % observer IC
    xhat1_d = 0.1;
    zhat1_d = 0.1;
    
    zhat2_d = 0;
    xhat2_d = 0;
    
    % Parameters
    mult = 10;
    c_lambda_1_1 = mult * 5;
    c_lambda_2_1 = mult * 100;
    c_alpha_1_1 = 0.75;
    
    c_theta_1 = 0;
    c_theta_2 = 0;
    
    c_lambda_p1_1 = abs(c_lambda_1_1 / (1 - c_theta_1));
    c_lambda_p2_1 = abs(c_lambda_2_1 / (1 - c_theta_2));
    
    % Integral part computation
    f_1 = @( x1_n )( -(x1_n^2 - 1)* x1_n );
    f_2 = @( x1_n )( -x1_n );
    
    I_val_f_1 = @(a, b)( -(1/(sign(b-a) *  max(abs( b-a ), 1e-12))) * ( (b^4)/4 - (b^2)/2 - ((a^4)/4 - (a^2)/2) ) );
    I_val_f_2 = @(a, b)( -(1/(sign(b-a) *  max(abs( b-a ), 1e-12))) * ( (b^2)/2 - (a^2)/2 ) );
    
    % Time loop to compute the system and the observators
    pourcent = 0;
    time = 0;
    uu = 0; % discrete sample
    cnt_sample = 1;
    
    % time-step division for the observer 
    mult_sample = 2000;
    
    u_switch = 1;
    count_u = 0;
    while time <= TMax
    
        uu = uu + 1;
    
        time_vec(uu) = Deltah * uu;
        time = Deltah * uu;
    
        % sine disturbance
        d_sine(uu) = 0.1 * sin(2*pi* 0.1 * time);
    
        x1_np = x1_n + Deltah * ( x2_n + f_1( x1_n ) * u_switch);
        x2_np = x2_n + Deltah * ( f_2( x1_n )  + d_sine(uu) );
    
        % log data
        x1_n_vec(uu) = x1_n;
        x2_n_vec(uu) = x2_n;
    
        % separate time-step for the observer
        if (uu >= mult_sample * cnt_sample  )
    
            % switch of the input
            if (count_u == 10)
    
                if (u_switch == 1)
                    u_switch = 0;
                else
                    u_switch = 1;
                end
    
                count_u = 1;
    
            else
    
                count_u = count_u + 1;
    
            end
    
            % sampled measurment
            y_meas = x1_n;
    
            cnt_sample = cnt_sample + 1;
    
            % log data
            time_vecS(cnt_sample) = Deltah * uu;
            u_switchS(cnt_sample) = u_switch;
    
            x1_vecS(cnt_sample) = x1_n ;
            x2_vecS(cnt_sample) = x2_n;
        
            % ======== Observer section ========
    
            %   First Observer stage
            xe_1 = y_meas - xhat1_d;
    
            [ cE_1, xProj_1 , borne_1 ] = Proj_function( c_alpha_1_1, c_lambda_p1_1, 1, xe_1, 1, mult_sample * Deltah);
            [ cE_2, xProj_2 , borne_2 ] = Proj_function( c_alpha_1_1, c_lambda_p2_1, 2, xe_1, 1, mult_sample * Deltah);
    
    
            xhat2_p = xhat2_d +  mult_sample * Deltah * (           c_lambda_2_1 * ( abs( xe_1 ) )^(2 * c_alpha_1_1 - 1 ) * xProj_2 ) + mult_sample * Deltah * f_2( x1_n ) ;
            xhat1_p = xhat1_d +  mult_sample * Deltah * ( xhat2_p + c_lambda_1_1 * ( abs( xe_1 ) )^c_alpha_1_1 * xProj_1 )            +  mult_sample * Deltah * f_1( x1_n ) * u_switch;
    
            %   Second Observer stage
            ze_1 = y_meas - zhat1_d;
    
            [ cE_1, zProj_1 , borne_1 ] = Proj_function( c_alpha_1_1, c_lambda_p1_1, 1, ze_1, 1, mult_sample * Deltah);
            [ cE_2, zProj_2 , borne_2 ] = Proj_function( c_alpha_1_1, c_lambda_p2_1, 2, ze_1, 1, mult_sample * Deltah);
    
            zhat2_p = zhat2_d +  mult_sample * Deltah * (       c_lambda_2_1 * ( abs( ze_1 ) )^(2 * c_alpha_1_1 - 1 ) * zProj_2 ) +  mult_sample * Deltah * I_val_f_2(x1_n, xhat1_p) ;
            zhat1_p = zhat1_d +  mult_sample * Deltah * ( (((zhat2_p)))  + c_lambda_1_1 * ( abs( ze_1 ) )^c_alpha_1_1 * zProj_1 ) +  mult_sample * Deltah * I_val_f_1(x1_n, xhat1_p) * u_switch;
    
            % updates
            zhat1_d = zhat1_p;
            zhat2_d = zhat2_p;

            xhat1_d = xhat1_p;
            xhat2_d = xhat2_p;
    
            % log data
            xhat1_d_vec(cnt_sample) = xhat1_d;
            xhat2_d_vec(cnt_sample) = xhat2_d;
    
            zhat1_d_vec(cnt_sample) = zhat1_d;
            zhat2_d_vec(cnt_sample) = zhat2_d;
    
            y_meas_vec(cnt_sample) = y_meas;
    
            % time display
            if ( time/TMax*100 > 10 * pourcent )
    
                pourcent = pourcent + 1;
                fprintf('-- %d ', 10 * pourcent)
            end
        end
    
        % Update the system states
        x1_n = x1_np;
        x2_n = x2_np;
    
    end
    fprintf("Done ! \n")
    
    fprintf("Plotting the results... \n")
    
    % Plot of the results
    
    ftSize = 50;
    
    figure(1)
    subplot(2,1,1)
    set(gcf,'Position', get(gcf,'Position') + [0,0,0,0])
    hold on
    plot( time_vec, x1_n_vec, '-k', 'linewidth', 4);
    plot( time_vecS, xhat1_d_vec, '--b', 'linewidth', 4);
    plot( time_vecS, zhat1_d_vec, '.r', 'linewidth', 4);
    legend('$x_1$ (m)','$\hat{x}_{1}$ (m)','$\hat{z}_{1}$ (m)','FontSize',ftSize, 'Interpreter','latex')
    xlim([0,20]);
    grid on
    set(gcf,'Color','w');
    set(gca,'FontSize',ftSize);
    subplot(2,1,2)
    set(gcf,'Position', get(gcf,'Position') + [0,0,0,0])
    hold on
    plot( time_vec, x2_n_vec, '-k', 'linewidth', 4);
    plot( time_vecS, xhat2_d_vec, '--b', 'linewidth', 4);
    plot( time_vecS, zhat2_d_vec, '--r', 'linewidth', 4);
    legend('$x_2$ (m/s)','$\hat{x}_{2}$ (m/s)','$\hat{z}_{2}$ (m/s)','FontSize',ftSize, 'Interpreter','latex')
    xlim([0,20]);
    grid on
    xlabel('Time [s]', 'FontSize',ftSize, 'Interpreter', 'LaTex');
    set(gcf,'Color','w');
    set(gca,'FontSize',ftSize);

    % figure(3)
    % plot(time_vecS, u_switchS, '-b', 'linewidth', 3);
    
    % Error and SSE computation
    x1_error = (x1_vecS - xhat1_d_vec);
    z1_error = (x1_vecS - zhat1_d_vec);
    x2_error = (x2_vecS - xhat2_d_vec);
    z2_error = (x2_vecS - zhat2_d_vec);
    
    
    figure(2)
    subplot(2,1,1)
    set(gcf,'Position', get(gcf,'Position') + [0,0,0,0])
    plot( time_vecS, (x1_error), '-b', 'linewidth', 4);
    hold on
    plot( time_vecS, (z1_error), '--r', 'linewidth', 4);
    legend('$e_{1, x}$ (m)','$e_{1, z}$ (m)','FontSize',ftSize, 'Interpreter','latex')
    
    grid on
    set(gcf,'Color','w');
    set(gca,'FontSize',ftSize);
    subplot(2,1,2)
    set(gcf,'Position', get(gcf,'Position') + [0,0,0,0])
    plot( time_vecS, (x2_error), '-b', 'linewidth', 4);
    hold on
    plot( time_vecS, (z2_error), '--r', 'linewidth', 4);
    legend('$e_{2, x}$ (m/s)','$e_{2, z}$ (m/s)','FontSize',ftSize, 'Interpreter','latex')
    xlabel('Time [s]', 'FontSize',ftSize, 'Interpreter', 'LaTex');
    grid on
    set(gcf,'Color','w');
    set(gca,'FontSize',ftSize);
    
    le_error = floor(length(x1_error(1:end))/2);
    
    fprintf("max (error x1) %f \n ", max( (x1_error(le_error:end))) );
    fprintf("max (error x2) %f \n ", max( (x2_error(le_error:end))) );
    fprintf("max (error z1) %f \n ", max( (z1_error(le_error:end))) );
    fprintf("max (error z2) %f \n ", max( (z2_error(le_error:end))) );
    
    fprintf("SSE (error x1) %f \n ", mean( (x1_error(le_error:end)).^2) );
    fprintf("SSE (error x2) %f \n ", mean( (x2_error(le_error:end)).^2) );
    fprintf("SSE (error z1) %f \n ", mean( (z1_error(le_error:end)).^2) );
    fprintf("SSE (error z2) %f \n ", mean( (z2_error(le_error:end)).^2) );
    
    %  End of the program
    fprintf("End of the program!")