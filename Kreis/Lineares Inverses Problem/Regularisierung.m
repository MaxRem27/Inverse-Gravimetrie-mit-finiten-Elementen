% Tikhonov-Regularisierung für das lineare Problem auf dem Kreis
% Jeder Parameter gehört zu einer Matrix, die im Funktional einen bestimmten Effekt bestraft
% Regularisierungsmatrizen: H (bestraft großen Abstand zum Mittelpunkt), Dx (bestraft Veränderungen in x-Richtung),
% Dy (bestraft Änderungen in y-Richtung), L (bestraft Krümmung)
% Lösen des LGS mittels projiziertem Gradientenverfahren, um negative Dichten zu verhindern
% -------------------------------------------------------------------------------------------------

function rho_approx_temp = Regularisierung(R,N,h,F_sat,V_sat,parameter,berandung,aktive_zellen,n_zellen,M_echt,rho_max)

  % Berandung in Polarkoordinaten
  num_points = size(berandung,2);                                               % Anzahl an Punkten der Berandung
  r_berandung = zeros(num_points,1); phi_berandung = zeros(num_points,1);
  for l = 1:num_points
    [r_berandung(l),phi_berandung(l)] = polar_coord(berandung(1,l),berandung(2,l));
  endfor

  % flag setzt die Berandung um (lineares Problem). Nur darunter Dichte ungleich 0
  flag = zeros(n_zellen,1);
  for k = 1:n_zellen

    % Berechnung Polarkoordinaten des Zellmittelpunkts
    i = aktive_zellen(k,1); j = aktive_zellen(k,2);
    x_coord = -R + (i-1/2)*h; y_coord = -R + (j-1/2)*h;
    [r_element,phi_element] = polar_coord(x_coord,y_coord);

    % Beurteilung ob Zelle innerhalb der Berandung liegt
    [~,min_index] = min(abs(phi_berandung-phi_element));
    if r_element <= r_berandung(min_index)                                      % nur Elemente innerhalb Berandung
      flag(k) = 1;
    endif

  endfor


  % Zuordnung der globalen Zellnummern zu Positionen in aktive_zellen. 0, wenn Zelle nicht aktiv
  zellen_index = zeros(N^2, 1);

  for k = 1:n_zellen
    num = aktive_zellen(k,3);
    zellen_index(num) = k;
  endfor
% -------------------------------------------------------------------------------------------------


  % Matrix H bestraft große r-Werte
  H = diag(zeros(n_zellen,1));
  alpha = 2;                                                                    % Exponent
  for k = 1:n_zellen

    % Berechnung Polarkoordinaten des Zellmittelpunkts
    i = aktive_zellen(k,1); j = aktive_zellen(k,2);
    x_coord = -R + (i-1/2)*h; y_coord = -R + (j-1/2)*h;
    [r_element,phi_element] = polar_coord(x_coord,y_coord);

    % Gewichtung der k.Zelle
    H(k,k) = r_element^alpha;

  endfor



  % Diskretisierter 2D-Laplace-Operator für das Kreisgebiet
  L = sparse(n_zellen,n_zellen);

  for k = 1:n_zellen

    % Nur aktive Zellen
    if ~flag(k)
      continue;
    endif

    % i- und j-Werte der aktuellen Zelle
    i = aktive_zellen(k,1); j = aktive_zellen(k,2);

    % Gitternummer der aktuellen Zelle
    num = aktive_zellen(k,3);

    % Linker Nachbar
    if i > 1                                                                    % nur dann existiert ein linker Nachbar
      num_left = num - 1;                                                       % Gitternummer der linken Nachbarzelle
      left = zellen_index(num_left);                                            % Nummer unter den aktiven Zellen

      if left > 0 && flag(left)                                                 % nur wenn linker Nachbar aktiv und innerhalb Berandung
        L(k,left) = 1/h^2;
        L(k,k) -= 1/h^2;
      endif
    endif

    % Rechter Nachbar
    if i < N
      num_right = num + 1;
      right = zellen_index(num_right);

      if right > 0 && flag(right)
        L(k,right) = 1/h^2;
        L(k,k) -= 1/h^2;
      endif
    endif

    % Unterer Nachbar
    if j > 1
      num_down = num - N;
      down = zellen_index(num_down);

      if down > 0 && flag(down)
        L(k,down) = 1/h^2;
        L(k,k) -= 1/h^2;
      endif
    endif

    % Oberer Nachbar
    if j < N
      num_up = num + N;
      up = zellen_index(num_up);

      if up > 0 && flag(up)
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

    % Wenn Zellen nebeneinander und beide aktiv, neue Zeile in der Matrix
    if (j == j_next && i_next == i+1 && flag(k) == flag(k+1))
      count += 1;
      Dx(count,k) = -1;
      Dx(count,k+1) = 1;
    endif

  endfor
  Dx = Dx(1:count,:);                                                           % Extrahieren der Nicht-Nullzeilen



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

      if (k_oben > 0 && flag(k) == flag(k_oben))                                % wenn oben aktiv und innerhalb Berandung
        count += 1;
        Dy(count,k) = -1;
        Dy(count,k_oben) = 1;
      endif

    endif

  endfor
  Dy = Dy(1:count,:);                                                           % Extrahieren der Nicht-Nullzeilen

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

  % Projiziertes Gradientenverfahren
  rho_temp = zeros(n_zellen,1);
  tau1 = 1 * 1/norm(K);                                                         % Schrittweite für Gradientenverfahren
  temp = 1:n_zellen;
  dichtezellen = temp(logical(flag));                                           % Zellen unterhalb Berandung, Dichte ungleich 0

  for k = 1:10000

    % Speichern der letzten Iteration
    rho_alt = rho_temp;

    % Update
    rho_temp(dichtezellen) = max(0, rho_temp(dichtezellen)...
    - tau1*(K(dichtezellen,dichtezellen)*rho_temp(dichtezellen) - l(dichtezellen))); % Projektion auf 0 falls nötig

    % Abbruchkriterium
    if ( k>100 && norm(rho_temp-rho_alt) < 1e-8 * (1 + norm(rho_temp)) )        % Abbruch, wenn Update klein und viele Iterationen
      break;
    endif

  endfor

  % Vergleich mit Gesamtmasse (Normierung)
  M_approx = h^2 * sum(rho_temp);
  rho_temp *= M_echt/M_approx;

  % Approximation
  rho_approx_temp = rho_temp;

endfunction

