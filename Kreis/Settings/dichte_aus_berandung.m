% Alle Elemente, deren Mittelpunkt innerhalb der Berandung liegt, werden als Teil der Erde identifiziert.
% Die Dichte kann dann für jedes Element separat angegeben werden
% ------------------------------------------------------------------------------------------------

function rho_temp = dichte_aus_berandung(R, N, h, berandung, aktive_zellen, n_zellen)

  % Vorbereitungen
  rho_temp = zeros(n_zellen,1);

  % Berandung in Polarkoordinaten
  num_points = size(berandung,2);                                               % Jede Spalte entspricht einem Punkt auf der Berandung
  r_berandung = zeros(1,num_points); phi_berandung = zeros(1,num_points);
  for l = 1:num_points
    [r_berandung(l),phi_berandung(l)] = polar_coord(berandung(1,l),berandung(2,l));
  endfor

  %Iteration über alle Elemente
  for k = 1:n_zellen

    % Berechnung der Koordinaten des Zellmittelpunkts
    i = aktive_zellen(k,1); j = aktive_zellen(k,2);
    x_mitte = -R + h/2 + (i-1)*h; y_mitte = -R + h/2 + (j-1)*h;

    % Zellmitten in Polarkoordinaten
    [r_element,phi_element] = polar_coord(x_mitte,y_mitte);

    % Vergleich aktuelle Zelle mit Berandung
    [~,min_index] = min(abs(phi_berandung-phi_element));                        % Vergleich mit dem winkel-nächsten Berandungspunkt
    if r_element <= r_berandung(min_index)                                      % nur Elemente innerhalb Berandung
      %rho_temp(k) = 10^x_mitte;                                                 % Dichte
      rho_temp(k) = 1;
    endif

  endfor

endfunction
