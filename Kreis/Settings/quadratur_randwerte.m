% Unterroutine zur Quadratur für die Randwerte, 2D-Mittelpunktregel
% Hier angepasst an Kreis
% -------------------------------------------------------------------------------------------------

function int = quadratur_randwerte(R, N, h, randknoten, aktive_zellen, n_zellen, rho, G)

  % Vorbereitungen
  int = 0;

  % x - und y - Koordinate des Randpunktes
  x_coord = -R + (randknoten(1)-1) * h;
  y_coord = -R + (randknoten(2)-1) * h;

  % Aufsummieren der Teilintegrale über die n_zellen Rechtecke
  for k = 1:n_zellen

    % nur aktive Zellen mit Dichte > 0 haben Beitrag
    if rho(k) > 0
      i = aktive_zellen(k,1); j = aktive_zellen(k,2);                           % Werte für i und j
      x_mitte = -R + (i-1/2) * h; y_mitte = -R + (j-1/2) * h;                   % Mittelpunkt der aktuellen Zelle
      int += rho(k)/sqrt((x_coord-x_mitte)^2+(y_coord-y_mitte)^2) * h^2;        % Beitrag zum Integralwert
    endif

  endfor

  % Gravitationskonstante dranmultiplizieren
  int *= G;

endfunction

