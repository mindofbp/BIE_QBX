function s = singleLayerKernel(x,y)
%singleLayerKernel Kernel for single layer potential
    s = -log(norm(x-y))/(2*pi);
end