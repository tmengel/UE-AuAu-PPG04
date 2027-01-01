#ifdef __CLING__
#pragma cling optimize(0)
#endif
void sigma_fit_cent7()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:27 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-4.474405,227.8704,25.35496);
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
   
   Double_t g_sigma_cent7_fx1008[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_sigma_cent7_fy1008[8] = { 1, 2.204034, 4.150856, 7.122057, 10.28718, 13.46876, 16.48199, 18.35653 };
   Double_t g_sigma_cent7_fex1008[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_sigma_cent7_fey1008[8] = { 0.0006352898, 0.001464792, 0.003085874, 0.006489518, 0.01154914, 0.01821628, 0.02565025, 0.03150232 };
   TGraphErrors *gre = new TGraphErrors(8,g_sigma_cent7_fx1008,g_sigma_cent7_fy1008,g_sigma_cent7_fex1008,g_sigma_cent7_fey1008);
   gre->SetName("g_sigma_cent7");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_sigma_cent71008 = new TH1F("Graph_g_sigma_cent71008","Graph",100,0,185.8);
   Graph_g_sigma_cent71008->SetMinimum(0);
   Graph_g_sigma_cent71008->SetMaximum(23.86349);
   Graph_g_sigma_cent71008->SetDirectory(nullptr);
   Graph_g_sigma_cent71008->SetStats(0);
   Graph_g_sigma_cent71008->SetLineWidth(2);
   Graph_g_sigma_cent71008->SetMarkerStyle(20);
   Graph_g_sigma_cent71008->SetMarkerSize(1.2);
   Graph_g_sigma_cent71008->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_sigma_cent71008->GetXaxis()->SetRange(1,101);
   Graph_g_sigma_cent71008->GetXaxis()->SetNdivisions(505);
   Graph_g_sigma_cent71008->GetXaxis()->SetLabelFont(42);
   Graph_g_sigma_cent71008->GetXaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent71008->GetXaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent71008->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent71008->GetXaxis()->SetTitleFont(42);
   Graph_g_sigma_cent71008->GetYaxis()->SetTitle("#bar{#sigma} / #bar{#sigma}^{1x1}");
   Graph_g_sigma_cent71008->GetYaxis()->SetNdivisions(505);
   Graph_g_sigma_cent71008->GetYaxis()->SetLabelFont(42);
   Graph_g_sigma_cent71008->GetYaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent71008->GetYaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent71008->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent71008->GetYaxis()->SetTitleFont(42);
   Graph_g_sigma_cent71008->GetZaxis()->SetLabelFont(42);
   Graph_g_sigma_cent71008->GetZaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent71008->GetZaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent71008->GetZaxis()->SetTitleOffset(1);
   Graph_g_sigma_cent71008->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_sigma_cent71008);
   
   gre->Draw("ap");
   
   TF1 *fit_sigma8 = new TF1("fit_sigma","x^[0]",0.5,170, TF1::EAddToList::kDefault);
   fit_sigma8->SetFillColor(19);
   fit_sigma8->SetFillStyle(0);
   fit_sigma8->SetMarkerStyle(20);
   fit_sigma8->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   fit_sigma8->SetLineColor(ci);
   fit_sigma8->SetLineStyle(2);
   fit_sigma8->SetLineWidth(2);
   fit_sigma8->GetXaxis()->SetLabelFont(42);
   fit_sigma8->GetXaxis()->SetLabelSize(0.05);
   fit_sigma8->GetXaxis()->SetTitleSize(0.05);
   fit_sigma8->GetXaxis()->SetTitleOffset(1.4);
   fit_sigma8->GetXaxis()->SetTitleFont(42);
   fit_sigma8->GetYaxis()->SetLabelFont(42);
   fit_sigma8->GetYaxis()->SetLabelSize(0.05);
   fit_sigma8->GetYaxis()->SetTitleSize(0.05);
   fit_sigma8->GetYaxis()->SetTitleOffset(1.4);
   fit_sigma8->GetYaxis()->SetTitleFont(42);
   fit_sigma8->SetParameter(0,0.5747468);
   fit_sigma8->SetParError(0,0);
   fit_sigma8->SetParLimits(0,0,0);
   fit_sigma8->Draw("SAME");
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
      tex = new TLatex(0.19,0.73,"14-16% Central");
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
