#ifdef __CLING__
#pragma cling optimize(0)
#endif
void sigma_fit_cent25()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:28 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-3.880638,227.8704,21.99028);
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
   
   Double_t g_sigma_cent25_fx1026[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_sigma_cent25_fy1026[8] = { 1, 2.159818, 3.974778, 6.626193, 9.33897, 11.9822, 14.41862, 15.92057 };
   Double_t g_sigma_cent25_fex1026[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_sigma_cent25_fey1026[8] = { 0.001048972, 0.002353605, 0.004609467, 0.008530626, 0.01355794, 0.01967504, 0.02631741, 0.03148882 };
   TGraphErrors *gre = new TGraphErrors(8,g_sigma_cent25_fx1026,g_sigma_cent25_fy1026,g_sigma_cent25_fex1026,g_sigma_cent25_fey1026);
   gre->SetName("g_sigma_cent25");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_sigma_cent251026 = new TH1F("Graph_g_sigma_cent251026","Graph",100,0,185.8);
   Graph_g_sigma_cent251026->SetMinimum(0);
   Graph_g_sigma_cent251026->SetMaximum(20.69674);
   Graph_g_sigma_cent251026->SetDirectory(nullptr);
   Graph_g_sigma_cent251026->SetStats(0);
   Graph_g_sigma_cent251026->SetLineWidth(2);
   Graph_g_sigma_cent251026->SetMarkerStyle(20);
   Graph_g_sigma_cent251026->SetMarkerSize(1.2);
   Graph_g_sigma_cent251026->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_sigma_cent251026->GetXaxis()->SetRange(1,101);
   Graph_g_sigma_cent251026->GetXaxis()->SetNdivisions(505);
   Graph_g_sigma_cent251026->GetXaxis()->SetLabelFont(42);
   Graph_g_sigma_cent251026->GetXaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent251026->GetXaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent251026->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent251026->GetXaxis()->SetTitleFont(42);
   Graph_g_sigma_cent251026->GetYaxis()->SetTitle("#bar{#sigma} / #bar{#sigma}^{1x1}");
   Graph_g_sigma_cent251026->GetYaxis()->SetNdivisions(505);
   Graph_g_sigma_cent251026->GetYaxis()->SetLabelFont(42);
   Graph_g_sigma_cent251026->GetYaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent251026->GetYaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent251026->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent251026->GetYaxis()->SetTitleFont(42);
   Graph_g_sigma_cent251026->GetZaxis()->SetLabelFont(42);
   Graph_g_sigma_cent251026->GetZaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent251026->GetZaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent251026->GetZaxis()->SetTitleOffset(1);
   Graph_g_sigma_cent251026->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_sigma_cent251026);
   
   gre->Draw("ap");
   
   TF1 *fit_sigma26 = new TF1("fit_sigma","x^[0]",0.5,170, TF1::EAddToList::kDefault);
   fit_sigma26->SetFillColor(19);
   fit_sigma26->SetFillStyle(0);
   fit_sigma26->SetMarkerStyle(20);
   fit_sigma26->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   fit_sigma26->SetLineColor(ci);
   fit_sigma26->SetLineStyle(2);
   fit_sigma26->SetLineWidth(2);
   fit_sigma26->GetXaxis()->SetLabelFont(42);
   fit_sigma26->GetXaxis()->SetLabelSize(0.05);
   fit_sigma26->GetXaxis()->SetTitleSize(0.05);
   fit_sigma26->GetXaxis()->SetTitleOffset(1.4);
   fit_sigma26->GetXaxis()->SetTitleFont(42);
   fit_sigma26->GetYaxis()->SetLabelFont(42);
   fit_sigma26->GetYaxis()->SetLabelSize(0.05);
   fit_sigma26->GetYaxis()->SetTitleSize(0.05);
   fit_sigma26->GetYaxis()->SetTitleOffset(1.4);
   fit_sigma26->GetYaxis()->SetTitleFont(42);
   fit_sigma26->SetParameter(0,0.5505334);
   fit_sigma26->SetParError(0,0);
   fit_sigma26->SetParLimits(0,0,0);
   fit_sigma26->Draw("SAME");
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
      tex = new TLatex(0.19,0.73,"50-52% Central");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.67,"k_{fit} = 0.55");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
