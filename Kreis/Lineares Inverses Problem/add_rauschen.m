% Addition eines normalverteilten Rauschens auf das Gravitationspotential
% -------------------------------------------------------------------------------------------------

function [V_gemessen_temp, delta_temp] = add_rauschen(V_echt,ungenauigkeit)

  standardrauschen = randn(length(V_echt),1);                                               % Vektor mit normalverteilten Einträgen
  rauschen = ungenauigkeit * (norm(V_echt) / norm(standardrauschen)) * standardrauschen;    % norm(rauschen) = ungenauigkeit * norm(V_echt)
  delta_temp = norm(rauschen);                                                              % Fehlerniveau
  V_gemessen_temp = V_echt + rauschen;

endfunction
