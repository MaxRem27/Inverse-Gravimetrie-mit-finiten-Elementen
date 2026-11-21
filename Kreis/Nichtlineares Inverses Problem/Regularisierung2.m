% Tikhonov-Regularisierung für das inverse Gravimetrieproblem auf dem Kreis
% Regularisierungsmatrizen: H (bestraft großen Abstand zum Mittelpunkt), Dx (bestraft Veränderungen in x-Richtung),
% Dy (bestraft Änderungen in y-Richtung), L (bestraft Krümmung)
% bekannt: Gesamtmasse und konstanter Dichtewert
% -------------------------------------------------------------------------------------------------

function rho_approx_temp = Regularisierung2(R,N,h,F_sat,V_sat,parameter,aktive_zellen,n_zellen,M_echt,rho_const)

  % Zuordnung Gitternummer zu Position in aktive_zellen. 0, wenn Zelle nicht aktiv
  zellen_index = zeros(N^2, 1);

  for k = 1:n_zellen
    num = aktive_zellen(k,3);                                                   % Gitternummer der aktiven Zelle
    zellen_index(num) = k;                                                      % der Gitternummer wird Nummer unter den aktiven Zellen zugeordnet
  endfor
% -------------------------------------------------------------------------------------------------


  % Matrix H bestraft große r-Werte
  H = diag(zeros(n_zellen,1));
  alpha = 3;                                                                    % Exponent
  for k = 1:n_zellen

    % Berechnung Polarkoordinaten des Zellmittelpunkts
    i = aktive_zellen(k,1); j = aktive_zellen(k,2);
    x_coord = -R + (i-1/2)*h; y_coord = -R + (j-1/2)*h;
    [r_element,phi_element] = polar_coord(x_coord,y_coord);

    % Gewicht für k.Zelle in Abhängigkeit der Entfernung der Mitte zum Ursprung
    H(k,k) = r_element^alpha;

  endfor



  % Diskretisierter 2D-Laplace-Operator für das Kreisgebiet
  L = sparse(n_zellen,n_zellen);

  for k = 1:n_zellen

    % i- und j-Werte der aktuellen Zelle
    i = aktive_zellen(k,1); j = aktive_zellen(k,2);

    % Gitternummer der aktuellen Zelle
    num = aktive_zellen(k,3);

    % Linker Nachbar
    if i > 1                                                                    % Zellen ganz links haben keinen linken Nachbar
      num_left = num - 1;                                                       % num bezeichnet Gitternummer, daher korrekt
      left = zellen_index(num_left);                                            % Zellennummer unter aktiven Zellen, 0 falls nicht aktiv

      if left > 0                                                               % nur dann ist die Zelle aktiv
        L(k,left) = 1/h^2;
        L(k,k) -= 1/h^2;
      endif
    endif

    % Rechter Nachbar
    if i < N                                                                    % Zellen ganz rechts haben keinen rechten Nachbar
      num_right = num + 1;
      right = zellen_index(num_right);

      if right > 0
        L(k,right) = 1/h^2;
        L(k,k) -= 1/h^2;
      endif
    endif

    % Unterer Nachbar
    if j > 1                                                                    % Zellen ganz unten haben keinen unteren Nachbar
      num_down = num - N;
      down = zellen_index(num_down);

      if down > 0
        L(k,down) = 1/h^2;
        L(k,k) -= 1/h^2;
      endif
    endif

    % Oberer Nachbar
    if j < N                                                                    % Zellen ganz oben haben keinen oberen Nachbar
      num_up = num + N;
      up = zellen_index(num_up);

      if up > 0
        L(k,up) = 1/h^2;
        L(k,k) -= 1/h^2;
      endif
    endif

  endfor



  % Matrix Dx bestraft Veränderungen in x-Richtung
  Dx = sparse(n_zellen, n_zellen);
  count = 0;
  for k = 1:n_zellen-1

    % Werte für i und j von dieser und nächster Zelle
    i = aktive_zellen(k,1); j = aktive_zellen(k,2);
    i_next = aktive_zellen(k+1,1); j_next = aktive_zellen(k+1,2);

    % Wenn Zellen nebeneinander, neue Zeile in der Matrix
    if (j == j_next && i_next == i+1)                                           % gilt das nicht, liegt ein Zeilenumbruch vor, keine Kopplung erwünscht
      count += 1;
      Dx(count,k) = -1;
      Dx(count,k+1) = 1;
    endif

  endfor
  Dx = Dx(1:count,:);                                                           % Extrahieren aller Nicht-Nullzeilen



  % Matrix Dy bestraft Veränderungen in y-Richtung
  Dy = sparse(n_zellen, n_zellen);
  count = 0;
  for k = 1:n_zellen

    % Werte für i und j für diese Zelle
    i = aktive_zellen(k,1); j = aktive_zellen(k,2);

    % oberste Zeile vermeiden
    if j < N

      % Gitternummer der Zelle direkt oberhalb
      num_oben = j*N+i;

      % Position dieser Zelle in aktive_zellen
      k_oben = zellen_index(num_oben);

      if (k_oben > 0)                                                           % nur dann ist die Zelle oben aktiv
        count += 1;
        Dy(count,k) = -1;
        Dy(count,k_oben) = 1;
      endif

    endif

  endfor
  Dy = Dy(1:count,:);                                                           % Extrahieren aller Nicht-Nullzeilen


% -------------------------------------------------------------------------------------------------

  % Berechnen der Vorfaktoren
  skalierung = norm(F_sat'*F_sat);                                              % Normierung der einzelnen Terme
  coeff_F = parameter(1);
  coeff_H = parameter(2) * skalierung * 1/norm(H'*H);
  coeff_Dx = parameter(3) * skalierung * 1/norm(Dx'*Dx);
  coeff_Dy = parameter(4) * skalierung * 1/norm(Dy'*Dy);
  coeff_L = parameter(5) * skalierung * 1/norm(L'*L);

  % Aufbauen LGS
  K = coeff_F*F_sat'*F_sat + coeff_H*H'*H + coeff_Dx*Dx'*Dx + coeff_Dy*Dy'*Dy + coeff_L*L'*L;
  l = F_sat'*V_sat;

  % Wir führen eine binäre Optimierung für mehrere Startverteilung durch. Kleinster Fehler gewinnt
  num_act = round(M_echt/(rho_const*h^2));                                      % Anzahl aktiver Zellen
  J_best = Inf;                                                                 % kleinster Fehler
  activate_best = zeros(n_zellen,1);                                            % beste Auswahl von Zellen mit Dichte
  n_startverteilungen = 3;                                                     % Anzahl an Durchläufen

  for start = 1:n_startverteilungen

      % Zufällige Startverteilung mit gleicher Masse
      activate_temp = zeros(n_zellen,1);
      perm = randperm(n_zellen);
      activate_temp(perm(1:num_act)) = 1;                                       % num_act zufällige Zellen werden aktiviert

      % binäre Optimierung, Auswählen der besten Zellen
      activate_temp = binOptim(n_zellen,100,activate_temp,K,l,num_act,rho_const);

      % Fehler-Funktional für gewählte Zellen
      J = 0.5*rho_const^2*activate_temp'*K*activate_temp - rho_const*activate_temp'*l;

      % Neue Verteilung wählen wenn Gesamtfehler kleiner
      if J < J_best
          J_best = J;
          activate_best = activate_temp;
      endif

      % Anzahl der Iteration ausgeben
      disp(start);

  endfor

  % fertige Approximation
  activate = activate_best;
  rho_approx_temp = rho_const*activate;


endfunction
