#ifdef __CLING__
#pragma cling optimize(0)
#endif
void sigma_fit_cent1()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:26 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-4.187084,227.8704,23.72681);
   c->SetFillColor(0);
   c->SetBorderMode(0);
   c->SetBorderSize(2);
   c->SetTickx(1);
   c->SetTicky(1);
   c->SetLeftMargin(0.15);
   c->SetRightMargin(0.15);
   c->SetTopMargin(0.05);
   c->SetBottomMargin(0.15);
   c->SetFrameBorderMode(0);
   c->SetFrameBorderMode(0);
   
   Double_t g_sigma_cent1_fx1002[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_sigma_cent1_fy1002[8] = { 1, 2.198397, 4.112581, 6.969219, 9.927153, 12.81904, 15.51374, 17.17778 };
   Double_t g_sigma_cent1_fex1002[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_sigma_cent1_fey1002[8] = { 0.0004998462, 0.001161641, 0.002489078, 0.005370731, 0.00969826, 0.01544659, 0.02194662, 0.02728854 };
   TGraphErrors *gre = new TGraphErrors(8,g_sigma_cent1_fx1002,g_sigma_cent1_fy1002,g_sigma_cent1_fex1002,g_sigma_cent1_fey1002);
   gre->SetName("g_sigma_cent1");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_sigma_cent11002 = new TH1F("Graph_g_sigma_cent11002","Graph",100,0,185.8);
   Graph_g_sigma_cent11002->SetMinimum(0);
   Graph_g_sigma_cent11002->SetMaximum(22.33111);
   Graph_g_sigma_cent11002->SetDirectory(nullptr);
   Graph_g_sigma_cent11002->SetStats(0);
   Graph_g_sigma_cent11002->SetLineWidth(2);
   Graph_g_sigma_cent11002->SetMarkerStyle(20);
   Graph_g_sigma_cent11002->SetMarkerSize(1.2);
   Graph_g_sigma_cent11002->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_sigma_cent11002->GetXaxis()->SetRange(1,101);
   Graph_g_sigma_cent11002->GetXaxis()->SetNdivisions(505);
   Graph_g_sigma_cent11002->GetXaxis()->SetLabelFont(42);
   Graph_g_sigma_cent11002->GetXaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent11002->GetXaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent11002->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent11002->GetXaxis()->SetTitleFont(42);
   Graph_g_sigma_cent11002->GetYaxis()->SetTitle("#bar{#sigma} / #bar{#sigma}^{1x1}");
   Graph_g_sigma_cent11002->GetYaxis()->SetNdivisions(505);
   Graph_g_sigma_cent11002->GetYaxis()->SetLabelFont(42);
   Graph_g_sigma_cent11002->GetYaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent11002->GetYaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent11002->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent11002->GetYaxis()->SetTitleFont(42);
   Graph_g_sigma_cent11002->GetZaxis()->SetLabelFont(42);
   Graph_g_sigma_cent11002->GetZaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent11002->GetZaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent11002->GetZaxis()->SetTitleOffset(1);
   Graph_g_sigma_cent11002->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_sigma_cent11002);
   
   gre->Draw("ap");
   
   TF1 *fit_sigma2 = new TF1("fit_sigma","x^[0]",0.5,170, TF1::EAddToList::kDefault);
   fit_sigma2->SetFillColor(19);
   fit_sigma2->SetFillStyle(0);
   fit_sigma2->SetMarkerStyle(20);
   fit_sigma2->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   fit_sigma2->SetLineColor(ci);
   fit_sigma2->SetLineStyle(2);
   fit_sigma2->SetLineWidth(2);
   fit_sigma2->GetXaxis()->SetLabelFont(42);
   fit_sigma2->GetXaxis()->SetLabelSize(0.05);
   fit_sigma2->GetXaxis()->SetTitleSize(0.05);
   fit_sigma2->GetXaxis()->SetTitleOffset(1.4);
   fit_sigma2->GetXaxis()->SetTitleFont(42);
   fit_sigma2->GetYaxis()->SetLabelFont(42);
   fit_sigma2->GetYaxis()->SetLabelSize(0.05);
   fit_sigma2->GetYaxis()->SetTitleSize(0.05);
   fit_sigma2->GetYaxis()->SetTitleOffset(1.4);
   fit_sigma2->GetYaxis()->SetTitleFont(42);
   fit_sigma2->SetParameter(0,0.5665292);
   fit_sigma2->SetParError(0,0);
   fit_sigma2->SetParLimits(0,0,0);
   fit_sigma2->Draw("SAME");
   TLatex *   tex = new TLatex(0.19,0.85,"#it{#bf{sPHENIX}} Preliminary");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.79,"Au+Au#kern[0.05]{#sqrt{s_{NN}} = 200 GeV}");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.73,"2-4% Central");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.67,"k_{fit} = 0.57");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
