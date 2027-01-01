#ifdef __CLING__
#pragma cling optimize(0)
#endif
void sigma_fit_cent9()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:27 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-4.497569,227.8704,25.48622);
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
   
   Double_t g_sigma_cent9_fx1010[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_sigma_cent9_fy1010[8] = { 1, 2.202799, 4.149219, 7.126723, 10.31226, 13.52027, 16.55742, 18.45156 };
   Double_t g_sigma_cent9_fex1010[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_sigma_cent9_fey1010[8] = { 0.0006777823, 0.001557654, 0.003259201, 0.006790284, 0.01201385, 0.0188517, 0.026468, 0.03248165 };
   TGraphErrors *gre = new TGraphErrors(8,g_sigma_cent9_fx1010,g_sigma_cent9_fy1010,g_sigma_cent9_fex1010,g_sigma_cent9_fey1010);
   gre->SetName("g_sigma_cent9");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_sigma_cent91010 = new TH1F("Graph_g_sigma_cent91010","Graph",100,0,185.8);
   Graph_g_sigma_cent91010->SetMinimum(0);
   Graph_g_sigma_cent91010->SetMaximum(23.98703);
   Graph_g_sigma_cent91010->SetDirectory(nullptr);
   Graph_g_sigma_cent91010->SetStats(0);
   Graph_g_sigma_cent91010->SetLineWidth(2);
   Graph_g_sigma_cent91010->SetMarkerStyle(20);
   Graph_g_sigma_cent91010->SetMarkerSize(1.2);
   Graph_g_sigma_cent91010->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_sigma_cent91010->GetXaxis()->SetRange(1,101);
   Graph_g_sigma_cent91010->GetXaxis()->SetNdivisions(505);
   Graph_g_sigma_cent91010->GetXaxis()->SetLabelFont(42);
   Graph_g_sigma_cent91010->GetXaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent91010->GetXaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent91010->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent91010->GetXaxis()->SetTitleFont(42);
   Graph_g_sigma_cent91010->GetYaxis()->SetTitle("#bar{#sigma} / #bar{#sigma}^{1x1}");
   Graph_g_sigma_cent91010->GetYaxis()->SetNdivisions(505);
   Graph_g_sigma_cent91010->GetYaxis()->SetLabelFont(42);
   Graph_g_sigma_cent91010->GetYaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent91010->GetYaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent91010->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent91010->GetYaxis()->SetTitleFont(42);
   Graph_g_sigma_cent91010->GetZaxis()->SetLabelFont(42);
   Graph_g_sigma_cent91010->GetZaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent91010->GetZaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent91010->GetZaxis()->SetTitleOffset(1);
   Graph_g_sigma_cent91010->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_sigma_cent91010);
   
   gre->Draw("ap");
   
   TF1 *fit_sigma10 = new TF1("fit_sigma","x^[0]",0.5,170, TF1::EAddToList::kDefault);
   fit_sigma10->SetFillColor(19);
   fit_sigma10->SetFillStyle(0);
   fit_sigma10->SetMarkerStyle(20);
   fit_sigma10->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   fit_sigma10->SetLineColor(ci);
   fit_sigma10->SetLineStyle(2);
   fit_sigma10->SetLineWidth(2);
   fit_sigma10->GetXaxis()->SetLabelFont(42);
   fit_sigma10->GetXaxis()->SetLabelSize(0.05);
   fit_sigma10->GetXaxis()->SetTitleSize(0.05);
   fit_sigma10->GetXaxis()->SetTitleOffset(1.4);
   fit_sigma10->GetXaxis()->SetTitleFont(42);
   fit_sigma10->GetYaxis()->SetLabelFont(42);
   fit_sigma10->GetYaxis()->SetLabelSize(0.05);
   fit_sigma10->GetYaxis()->SetTitleSize(0.05);
   fit_sigma10->GetYaxis()->SetTitleOffset(1.4);
   fit_sigma10->GetYaxis()->SetTitleFont(42);
   fit_sigma10->SetParameter(0,0.5752374);
   fit_sigma10->SetParError(0,0);
   fit_sigma10->SetParLimits(0,0,0);
   fit_sigma10->Draw("SAME");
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
      tex = new TLatex(0.19,0.73,"18-20% Central");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.67,"k_{fit} = 0.58");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
