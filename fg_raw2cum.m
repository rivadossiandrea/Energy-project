function c = fg_raw2cum(m)
% FG_RAW2CUM  Cumulants c_1..c_4 from the raw moments m = [E Z, E Z^2, E Z^3, E Z^4].
c = [m(1), m(2)-m(1)^2, m(3)-3*m(1)*m(2)+2*m(1)^3, m(4)-4*m(1)*m(3)-3*m(2)^2+12*m(1)^2*m(2)-6*m(1)^4];
end
