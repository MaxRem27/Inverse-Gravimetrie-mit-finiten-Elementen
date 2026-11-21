% Alle Elemente, deren Mittelpunkt unterhalb der Berandung liegt, werden als Teil der Erde identifiziert.
% Die Dichte kann dann für jedes Element separat angegeben werden
% ------------------------------------------------------------------------------------------------

function rho_temp = dichte_aus_berandung(N, hx, hy, berandung_func)

  % Vorbereitungen
  rho_temp = zeros(N^2,1);

  %Iteration über alle Elemente
  for j = 1:N
    y_mitte = (j-1)*hy + hy/2;                                                  % y-Wert des Mittelpunkts
    for i = 1:N
      x_mitte = (i-1)*hx + hx/2;                                                % x-Wert des Mittelpunkts

      if y_mitte < berandung_func(x_mitte)                                      % alle Elemente unterhalb Berandung
        element_nummer = (j-1)*N + i;                                           % globale Elementnummer
        %rho_temp(element_nummer) = 10^(1-x_mitte);                              % Dichte
        rho_temp(element_nummer) = 1;
      endif

    endfor
  endfor

endfunction
