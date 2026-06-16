function [d] = doubleLayerKernel(x, y, ny)
%doubleLayerKernel Kernel for the double layer potential
%
% This is the complex representation of the 2D Laplace kernel
    num = ny;
    denom = 2*pi * (x-y);

    d = num/denom;
end
