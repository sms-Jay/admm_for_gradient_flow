function fit=fit_residual_contraction(k,residual)
% Show k=0 and fit all finite positive residuals from k=1 onward.
plotIndices=find(isfinite(k) & isfinite(residual) & residual>0);
indices=plotIndices(k(plotIndices)>=1);
fit=struct('q',NaN,'plot_indices',plotIndices,'indices',indices,'values',[]);
if numel(unique(k(indices)))<2,return;end
coefficients=polyfit(k(indices),log(residual(indices)),1);
fit.q=exp(coefficients(1));
fit.values=exp(polyval(coefficients,k(indices)));
end
