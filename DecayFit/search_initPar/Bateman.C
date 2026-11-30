#include <TH1D.h>
#include <TMath.h>
#include <TF1.h>
#include <vector>
#include <iostream>

double Bateman(double *x, double *par){
  // par[0] = particle[n] activity;par[i] = half-life of particle_i(i>0)
  int n = par[0];
  double A = par[1];
  std::vector<double> lam;
  for(int i=2;i<n+2;i++){
    lam.push_back(0.693/par[i]);
  }


  double mul = 1;
  double sum = 0;
  for(int i=0;i<lam.size();i++){
    if(i>=1 && (i<lam.size()-1)) mul = mul*lam[i];
    double denominator = 1;
    for(int j=0;j<lam.size();j++){
      if(j==i) continue;
      denominator = denominator * (lam[j] - lam[i]);
    }
    sum += TMath::Exp(-lam[i]*x[0])/denominator;
  }
  if(lam.size()==1) return A*mul*sum;
  return (lam.back())*(A*mul*sum);
}
