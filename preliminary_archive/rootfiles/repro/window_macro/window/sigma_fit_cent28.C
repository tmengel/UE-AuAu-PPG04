#ifdef __CLING__
#pragma cling optimize(0)
#endif
void sigma_fit_cent28()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:28 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-3.721934,227.8704,21.09096);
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
   
   Double_t g_sigma_cent28_fx1029[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_sigma_cent28_fy1029[8] = { 1, 2.145159, 3.923002, 6.487462, 9.077448, 11.57354, 13.85406, 15.26947 };
   Double_t g_sigma_cent28_fex1029[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_sigma_cent28_fey1029[8] = { 0.001095246, 0.002441658, 0.004733791, 0.008599475, 0.01340493, 0.01915111, 0.02536491, 0.03025782 };
   TGraphErrors *gre = new TGraphErrors(8,g_sigma_cent28_fx1029,g_sigma_cent28_fy1029,g_sigma_cent28_fex1029,g_sigma_cent28_fey1029);
   gre->SetName("g_sigma_cent28");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_sigma_cent281029 = new TH1F("Graph_g_sigma_cent281029","Graph",100,0,185.8);
   Graph_g_sigma_cent281029->SetMinimum(0);
   Graph_g_sigma_cent281029->SetMaximum(19.85032);
   Graph_g_sigma_cent281029->SetDirectory(nullptr);
   Graph_g_sigma_cent281029->SetStats(0);
   Graph_g_sigma_cent281029->SetLineWidth(2);
   Graph_g_sigma_cent281029->SetMarkerStyle(20);
   Graph_g_sigma_cent281029->SetMarkerSize(1.2);
   Graph_g_sigma_cent281029->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_sigma_cent281029->GetXaxis()->SetRange(1,101);
   Graph_g_sigma_cent281029->GetXaxis()->SetNdivisions(505);
   Graph_g_sigma_cent281029->GetXaxis()->SetLabelFont(42);
   Graph_g_sigma_cent281029->GetXaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent281029->GetXaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent281029->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent281029->GetXaxis()->SetTitleFont(42);
   Graph_g_sigma_cent281029->GetYaxis()->SetTitle("#bar{#sigma} / #bar{#sigma}^{1x1}");
   Graph_g_sigma_cent281029->GetYaxis()->SetNdivisions(505);
   Graph_g_sigma_cent281029->GetYaxis()->SetLabelFont(42);
   Graph_g_sigma_cent281029->GetYaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent281029->GetYaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent281029->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent281029->GetYaxis()->SetTitleFont(42);
   Graph_g_sigma_cent281029->GetZaxis()->SetLabelFont(42);
   Graph_g_sigma_cent281029->GetZaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent281029->GetZaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent281029->GetZaxis()->SetTitleOffset(1);
   Graph_g_sigma_cent281029->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_sigma_cent281029);
   
   gre->Draw("ap");
   
   TF1 *fit_sigma29 = new TF1("fit_sigma","x^[0]",0.5,170, TF1::EAddToList::kDefault);
   fit_sigma29->SetFillColor(19);
   fit_sigma29->SetFillStyle(0);
   fit_sigma29->SetMarkerStyle(20);
   fit_sigma29->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   fit_sigma29->SetLineColor(ci);
   fit_sigma29->SetLineStyle(2);
   fit_sigma29->SetLineWidth(2);
   fit_sigma29->GetXaxis()->SetLabelFont(42);
   fit_sigma29->GetXaxis()->SetLabelSize(0.05);
   fit_sigma29->GetXaxis()->SetTitleSize(0.05);
   fit_sigma29->GetXaxis()->SetTitleOffset(1.4);
   fit_sigma29->GetXaxis()->SetTitleFont(42);
   fit_sigma29->GetYaxis()->SetLabelFont(42);
   fit_sigma29->GetYaxis()->SetLabelSize(0.05);
   fit_sigma29->GetYaxis()->SetTitleSize(0.05);
   fit_sigma29->GetYaxis()->SetTitleOffset(1.4);
   fit_sigma29->GetYaxis()->SetTitleFont(42);
   fit_sigma29->SetParameter(0,0.5431969);
   fit_sigma29->SetParError(0,0);
   fit_sigma29->SetParLimits(0,0,0);
   fit_sigma29->Draw("SAME");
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
      tex = new TLatex(0.19,0.73,"56-58% Central");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.67,"k_{fit} = 0.54");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
