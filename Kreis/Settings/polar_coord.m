% Umrechnung von kartesischen Koordinaten in Polarkoordinaten
% -------------------------------------------------------------------------------------------------

function [r,phi] = polar_coord(x,y)

  % Radius
  r = sqrt(x^2+y^2);

  % Winkel mit Fallunterscheidung
  if x>0
    phi = atan(y/x);

  elseif x==0
    if y<0
      phi = -pi/2;
    elseif y>0
      phi = pi/2;
    else
      phi = 0;
    endif

  else
    phi = pi - atan(-y/x);
  endif

endfunction
