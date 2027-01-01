#ifdef __CLING__
#pragma cling optimize(0)
#endif
void sigma_fit_cent33()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:29 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-3.503481,227.8704,19.85306);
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
   
   Double_t g_sigma_cent33_fx1034[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_sigma_cent33_fy1034[8] = { 1, 2.118434, 3.832705, 6.271837, 8.700624, 11.01382, 13.10049, 14.37325 };
   Double_t g_sigma_cent33_fex1034[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_sigma_cent33_fey1034[8] = { 0.001087078, 0.002420023, 0.004664496, 0.008384722, 0.01289432, 0.01820213, 0.02389711, 0.02839826 };
   TGraphErrors *gre = new TGraphErrors(8,g_sigma_cent33_fx1034,g_sigma_cent33_fy1034,g_sigma_cent33_fex1034,g_sigma_cent33_fey1034);
   gre->SetName("g_sigma_cent33");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_sigma_cent331034 = new TH1F("Graph_g_sigma_cent331034","Graph",100,0,185.8);
   Graph_g_sigma_cent331034->SetMinimum(0);
   Graph_g_sigma_cent331034->SetMaximum(18.68523);
   Graph_g_sigma_cent331034->SetDirectory(nullptr);
   Graph_g_sigma_cent331034->SetStats(0);
   Graph_g_sigma_cent331034->SetLineWidth(2);
   Graph_g_sigma_cent331034->SetMarkerStyle(20);
   Graph_g_sigma_cent331034->SetMarkerSize(1.2);
   Graph_g_sigma_cent331034->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_sigma_cent331034->GetXaxis()->SetRange(1,101);
   Graph_g_sigma_cent331034->GetXaxis()->SetNdivisions(505);
   Graph_g_sigma_cent331034->GetXaxis()->SetLabelFont(42);
   Graph_g_sigma_cent331034->GetXaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent331034->GetXaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent331034->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent331034->GetXaxis()->SetTitleFont(42);
   Graph_g_sigma_cent331034->GetYaxis()->SetTitle("#bar{#sigma} / #bar{#sigma}^{1x1}");
   Graph_g_sigma_cent331034->GetYaxis()->SetNdivisions(505);
   Graph_g_sigma_cent331034->GetYaxis()->SetLabelFont(42);
   Graph_g_sigma_cent331034->GetYaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent331034->GetYaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent331034->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent331034->GetYaxis()->SetTitleFont(42);
   Graph_g_sigma_cent331034->GetZaxis()->SetLabelFont(42);
   Graph_g_sigma_cent331034->GetZaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent331034->GetZaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent331034->GetZaxis()->SetTitleOffset(1);
   Graph_g_sigma_cent331034->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_sigma_cent331034);
   
   gre->Draw("ap");
   
   TF1 *fit_sigma34 = new TF1("fit_sigma","x^[0]",0.5,170, TF1::EAddToList::kDefault);
   fit_sigma34->SetFillColor(19);
   fit_sigma34->SetFillStyle(0);
   fit_sigma34->SetMarkerStyle(20);
   fit_sigma34->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   fit_sigma34->SetLineColor(ci);
   fit_sigma34->SetLineStyle(2);
   fit_sigma34->SetLineWidth(2);
   fit_sigma34->GetXaxis()->SetLabelFont(42);
   fit_sigma34->GetXaxis()->SetLabelSize(0.05);
   fit_sigma34->GetXaxis()->SetTitleSize(0.05);
   fit_sigma34->GetXaxis()->SetTitleOffset(1.4);
   fit_sigma34->GetXaxis()->SetTitleFont(42);
   fit_sigma34->GetYaxis()->SetLabelFont(42);
   fit_sigma34->GetYaxis()->SetLabelSize(0.05);
   fit_sigma34->GetYaxis()->SetTitleSize(0.05);
   fit_sigma34->GetYaxis()->SetTitleOffset(1.4);
   fit_sigma34->GetYaxis()->SetTitleFont(42);
   fit_sigma34->SetParameter(0,0.5323541);
   fit_sigma34->SetParError(0,0);
   fit_sigma34->SetParLimits(0,0,0);
   fit_sigma34->Draw("SAME");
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
      tex = new TLatex(0.19,0.73,"66-68% Central");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.67,"k_{fit} = 0.53");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
