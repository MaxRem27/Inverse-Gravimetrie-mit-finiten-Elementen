% Unterroutine zur Quadratur für die Randwerte mit 2D-Mittelpunktsregel
% Hier wird von einem quadratischen Rechengebiet ausgegangen
% -------------------------------------------------------------------------------------------------

function int = quadratur_rand(N, hx, hy, randknoten, rho, G)

  % Vorbereitungen
  int = 0;

  % x - und y - Koordinate des Randpunktes
  x_coord = (randknoten(1)-1) * hx;
  y_coord = (randknoten(2)-1) * hy;

  % Aufsummieren der Teilintegrale über die N^2 Rechtecke
  for k = 1:N^2

    if rho(k) > 0
      i = mod(k-1,N);                                                           % Anzahl Schritte nach rechts
      j = floor((k-1)/N);                                                       % Anzahl Schritte nach oben
      x_mitte = (i+1/2) * hx; y_mitte = (j+1/2) * hy;                           % Mittelpunkt der aktuellen Zelle
      int += rho(k)/sqrt((x_coord-x_mitte)^2+(y_coord-y_mitte)^2) * hx * hy;    % Beitrag zum Integralwert
    endif

  endfor

  % Gravitationskonstante dranmultiplizieren
  int *= G;

endfunction

