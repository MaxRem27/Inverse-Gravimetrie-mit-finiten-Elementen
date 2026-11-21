% Unterroutine zur Quadratur für die Vergleichslösung
% -------------------------------------------------------------------------------------------------

function int = quadratur_vergleichsloesung(R, h, aktive_zellen, aktive_knoten, n_zellen, n_knoten, rho, G)

  % Vorbereitungen
  int = zeros(n_knoten,1);                                                      % Integralwert

  % Integration für jeden Knoten (x_coord,y_coord)
  for k = 1:n_knoten

    % Koordinaten des Knotens
    i = aktive_knoten(k,1); j = aktive_knoten(k,2);
    x_coord = -R + (i-1)*h; y_coord = -R + (j-1)*h;

    % Aufteilen des Integrals in n_zellen Teilintegrale mit konstanter Dichte
    for l = 1:n_zellen
      x_0 = -R + (aktive_zellen(l,1)-1)*h;                                      % kleiner x-Wert
      y_0 = -R + (aktive_zellen(l,2)-1)*h;                                      % kleiner y-Wert
      x_1 = x_0 + h; y_1 = y_0 + h;                                             % größerer Wert für x und y
      I_m = gaussquadratur(x_0,x_1,y_0,y_1,x_coord,y_coord);                    % m. Teilintegral
      int(k) += rho(l) * I_m;
    endfor

  endfor

  % Gravitationskonstante dranmultiplizieren
  int *= G;

endfunction
