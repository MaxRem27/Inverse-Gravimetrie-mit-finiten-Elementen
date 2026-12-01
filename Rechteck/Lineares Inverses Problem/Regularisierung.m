% Tikhonov-Regularisierung für das lineare Problem auf dem Rechteck

% Jeder Parameter gehört zu einer Matrix, die im Funktional einen bestimmten Effekt bestraft
% Regularisierungsmatrizen: H (bestraft große y-Werte), Dx (bestraft Veränderungen in x-Richtung),
% Dy (bestraft Veränderung in y-Richtung), L (bestraft Krümmung), M (bestraft Konzentration in der Mitte)

% Lösen des LGS mittels projiziertem Gradientenverfahren, um negative Dichten zu verhindern
% -------------------------------------------------------------------------------------------------

function rho_approx_temp = Regularisierung(N,hx,hy,F_sat,V_sat,parameter,berandung,M_echt,rho_max)

  % flag setzt die Berandung um (lineares Problem). Nur darunter Dichte ungleich 0
  flag = zeros(N^2,1);
  for j = 1:N
    y_coord = (j-1/2)*hy;                                                       % y-Koordinate des Zellmittelpunkts
    for i = 1:N
      num = (j-1)*N+i;                                                          % globale Knotennummer
      x_coord = (i-1/2)*hx;                                                     % x-Koordinate des Zellmittelpunkts
      if y_coord <= berandung(x_coord)
        flag(num) = 1;                                                          % Wenn Zelle unterhalb Berandung, akzeptiere
      endif
    endfor
  endfor

  % -----------------------------------------------------------------------------------------------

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

      % Nur aktive Zellen
      if ~flag(num)
        continue;                                                               % Weiter bei deaktivierten Zellen
      endif

      % Linker Nachbarn
      if i > 1
        left = num - 1;                                                         % Knotennummer links
        if flag(left)                                                           % nur wenn links auch aktiv
          L(num, left) = 1 / hx^2;
          L(num, num) -= 1 / hx^2;
        endif
      endif

      % Rechter Nachbar
      if i < N
        right = num + 1;                                                        % Knotennummer rechts
        if flag(right)                                                          % nur wenn rechts auch aktiv
          L(num, right) = 1 / hx^2;
          L(num, num) -= 1 / hx^2;
        endif
      endif

      % Unterer Nachbar
      if j > 1
        down = num - N;                                                         % Knotennummer unten
        if flag(down)                                                           % nur wenn unten auch aktiv
          L(num, down) = 1 / hy^2;
          L(num, num) -= 1 / hy^2;
        endif
      endif

      % Oberer Nachbar
      if j < N
        up = num + N;                                                           % Knotennummer oben
        if flag(up)                                                             % nur wenn oben auch aktiv
          L(num, up) = 1 / hy^2;
          L(num, num) -= 1 / hy^2;
        endif
      endif

    endfor
  endfor

  % Matrix Dx bestraft Veränderungen in x-Richtung
  Dx = sparse(N*(N-1),N^2);
  k = 0;
  for j = 1:N                                                                   % Durchlaufen aller Zeilen
      for i = 1:N-1                                                             % nur bis N-1, keine Verknüpfung zur nächsten Zeile
          k = k + 1;

          num1 = (j-1)*N + i;                                                   % globale Zellennummer
          num2 = num1 + 1;                                                      % Zelle rechts daneben

          if (flag(num1) == flag(num2))
            Dx(k,num1) = -1;
            Dx(k,num2) =  1;
          endif

      endfor
  endfor

  % Matrix Dy bestraft Veränderungen in y-Richtung
  Dy = sparse(N*(N-1), N^2);
  k = 0;
  for j = 1:N-1                                                                 % nur bis N-1, keine Verknüpfung zur nächsten Spalte
      for i = 1:N                                                               % Durchlaufen aller Spalten
          k = k + 1;                                                            % Durchzählen

          num1 = (j-1)*N + i;                                                   % globale Zellennummer
          num2 = num1 + N;                                                      % Zelle darüber

          if flag(num1) == flag(num2)
              Dy(k,num1) = -1;
              Dy(k,num2) =  1;
          endif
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

  % Projiziertes Gradientenverfahren
  rho_temp = zeros(N^2,1);
  tau1 = 2 * 1/norm(K);                                                         % Schrittweite für Gradientenverfahren
  temp = 1:N^2;
  aktiv = temp(logical(flag));                                                  % Zellen unterhalb Berandung, Dichte ungleich 0  % Steuerung der Schrittweite
  for k = 1:10000

    % Speichern der letzten Iteration
    rho_alt = rho_temp;

    % Update
    rho_temp(aktiv) = max(0,rho_temp(aktiv) - ...
    tau1*(K(aktiv,aktiv)*rho_temp(aktiv) - l(aktiv)));                          % Projektion auf 0 falls nötig

    % Abbruchkriterium
    if ( k>100 && norm(rho_temp-rho_alt) < 1e-8 * (1 + norm(rho_temp)) )        % Abbruch, wenn Update klein und viele Iterationen
      break;
    endif

  endfor

  % Vergleich mit Gesamtmasse
  M_approx = hx * hy * sum(rho_temp);
  rho_temp *= M_echt/M_approx;

  % Approximation
  rho_approx_temp = rho_temp;

endfunction

