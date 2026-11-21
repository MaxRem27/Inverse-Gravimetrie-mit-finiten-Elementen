% Tikhonov-Regularisierung als Lösung für das nichtlineare Problem auf dem Rechteck
%
% Jeder Parameter gehört zu einer Matrix, die im Funktional einen bestimmten Effekt bestraft
% Regularisierungsmatrizen: H (bestraft große y-Werte), M (bestraft Konzentration in der Mitte),
% Dx (bestraft Veränderung in x-Richtung), Dy (bestraft Veränderung in y-Richtung),
% L (bestraft Krümmung
%
% Lösen des LGS mittels binärer Optimierung
% -------------------------------------------------------------------------------------------------

function rho_approx_temp = Regularisierung2(N,hx,hy,F_sat,V_sat,parameter,M_echt,rho_const)

  % Matrix H bestraft große y-Werte
  H = diag(zeros(N^2,1));
  alpha = 2;                                                                    % Exponent
  for j = 1:N
    for i = 1:N
      num = (j-1)*N+i;                                                          % globale Knotennummer
      y_coord = (j-1/2)*hy;                                                     % y-Koordinate des Zellmittelpunkts
      H(num,num) = y_coord^alpha;                                               % großer Eintrag für großen y-Wert
    endfor
  endfor

  % Matrix M bestraft Konzentration der Masse in der Mitte (bzgl horizontaler Verteilung)
  M = diag(zeros(N^2,1));
  beta = 2;                                                                     % Exponent
  for j = 1:N
    for i = 1:N
      num = (j-1)*N+i;                                                          % globale Knotennummer
      x_coord = (i-1/2)*hx;                                                     % x-Koordinate des Zellmittelpunkts
      M(num,num) = 1/(abs(x_coord-.5)^beta);                                    % großer Eintrag am linken und rechten Rand
    endfor
  endfor

  % Diskretisierter 2D-Laplace-Operator
  L = sparse(N^2, N^2);
  for j = 1:N
    for i = 1:N

      % Vorbereitungen
      num = (j-1)*N + i;                                                        % gloabale Knotennummer

      % Linker Nachbarn
      if i > 1                                                                  % Knoten ganz links haben keinen linken Nachbarn
        left = num - 1;                                                         % Knotennummer links
        L(num, left) = 1 / hx^2;
        L(num, num) -= 1 / hx^2;
      endif

      % Rechter Nachbar
      if i < N                                                                  % Knoten ganz rechts haben keinen rechten Nachbarn
        right = num + 1;                                                        % Knotennummer rechts
        L(num, right) = 1 / hx^2;
        L(num, num) -= 1 / hx^2;
      endif

      % Unterer Nachbar
      if j > 1                                                                  % Knoten ganz unten haben keinen unteren Nachbarn
        down = num - N;                                                         % Knotennummer unten
        L(num, down) = 1 / hy^2;
        L(num, num) -= 1 / hy^2;
      endif

      % Oberer Nachbar
      if j < N                                                                  % Knoten ganz oben haben keinen oberen Nachbarn
        up = num + N;                                                           % Knotennummer oben
        L(num, up) = 1 / hy^2;
        L(num, num) -= 1 / hy^2;
      endif

    endfor
  endfor

  % Matrix Dx bestraft Veränderungen in x-Richtung
  Dx = sparse(N*(N-1),N^2);
  k = 0;
  for j = 1:N                                                                   % Durchlaufen aller Zeilen
      for i = 1:N-1                                                             % nur bis N-1, für N ist Zelle nicht mehr Nachbar
          k = k + 1;

          num1 = (j-1)*N + i;                                                   % globale Zellennummer
          num2 = num1 + 1;                                                      % Zelle rechts daneben

          Dx(k,num1) = -1;
          Dx(k,num2) =  1;

      endfor
  endfor

  % Matrix Dy bestraft Veränderungen in y-Richtung
  Dy = sparse(N*(N-1), N^2);
  k = 0;
  for j = 1:N-1                                                                 % nur bis N-1, für N ist Zelle nicht mehr Nachbar
      for i = 1:N                                                               % Durchlaufen aller Spalten
          k = k + 1;                                                            % Durchzählen

          num1 = (j-1)*N + i;                                                   % globale Zellennummer
          num2 = num1 + N;                                                      % Zelle darüber

            Dy(k,num1) = -1;
            Dy(k,num2) =  1;

      endfor
  endfor

% -------------------------------------------------------------------------------------------------

  % Berechnen der Vorfaktoren
  skalierung = norm(F_sat'*F_sat);                                              % Normierung der einzelnen Terme
  coeff_F = parameter(1);
  coeff_H = parameter(2) * skalierung * 1/norm(H'*H);
  coeff_Dx = parameter(3) * skalierung * 1/norm(Dx'*Dx);
  coeff_Dy = parameter(4) * skalierung * 1/norm(Dy'*Dy);
  coeff_L = parameter(5) * skalierung * 1/norm(L'*L);
  coeff_M = parameter(6) * skalierung * 1/norm(M'*M);

  % Aufbauen LGS
  K = coeff_F * F_sat'*F_sat + coeff_H * H'*H + coeff_Dx * Dx'*Dx + coeff_Dy * Dy'*Dy;
  K += coeff_L * L'*L + coeff_M * M'*M;
  l = F_sat'*V_sat;


  % Wir führen eine binäre Optimierung für mehrere Startverteilung durch. Kleinster Fehler gewinnt
  num_act = round(M_echt/(rho_const*hx*hy));                                    % Anzahl aktiver Zellen
  J_best = Inf;
  activate_best = zeros(N^2,1);                                                 % Merken der besten Auswahl dichtebehafteter Zellen
  n_startverteilungen = 3;                                                      % Anzahl an Durchläufen

  for start = 1:n_startverteilungen

      % Zufällige Startverteilung mit gleicher Masse
      activate_temp = zeros(N^2,1);
      perm = randperm(N^2);
      activate_temp(perm(1:num_act)) = 1;

      % binäre Optimierung für Auswahl dichtebehafteter Zellen
      activate_temp = binOptim(N,100,activate_temp,K,l,num_act,rho_const);

      % Fehler-Funktional berechnen
      J = 0.5*rho_const^2*activate_temp'*K*activate_temp - rho_const*activate_temp'*l;

      % Neue Verteilung wählen wenn Gesamtfehler kleiner
      if J < J_best
          J_best = J;
          activate_best = activate_temp;
      endif

      % Ausgabe der aktuellen Iteration
      disp(start);

  endfor

  % fertige Approximation
  activate = activate_best;
  rho_approx_temp = rho_const*activate;


endfunction

