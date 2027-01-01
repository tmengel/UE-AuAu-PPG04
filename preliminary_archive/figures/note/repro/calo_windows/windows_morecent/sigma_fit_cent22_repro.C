#ifdef __CLING__
#pragma cling optimize(0)
#endif
void sigma_fit_cent22()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:28 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-4.04027,227.8704,22.89487);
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
   
   Double_t g_sigma_cent22_fx1023[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_sigma_cent22_fy1023[8] = { 1, 2.171627, 4.02141, 6.756984, 9.590281, 12.37797, 14.97057, 16.57547 };
   Double_t g_sigma_cent22_fex1023[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_sigma_cent22_fey1023[8] = { 0.0009865704, 0.002223821, 0.00441168, 0.008337637, 0.01350646, 0.01991169, 0.02691976, 0.03237727 };
   TGraphErrors *gre = new TGraphErrors(8,g_sigma_cent22_fx1023,g_sigma_cent22_fy1023,g_sigma_cent22_fex1023,g_sigma_cent22_fey1023);
   gre->SetName("g_sigma_cent22");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_sigma_cent221023 = new TH1F("Graph_g_sigma_cent221023","Graph",100,0,185.8);
   Graph_g_sigma_cent221023->SetMinimum(0);
   Graph_g_sigma_cent221023->SetMaximum(21.54811);
   Graph_g_sigma_cent221023->SetDirectory(nullptr);
   Graph_g_sigma_cent221023->SetStats(0);
   Graph_g_sigma_cent221023->SetLineWidth(2);
   Graph_g_sigma_cent221023->SetMarkerStyle(20);
   Graph_g_sigma_cent221023->SetMarkerSize(1.2);
   Graph_g_sigma_cent221023->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_sigma_cent221023->GetXaxis()->SetRange(1,101);
   Graph_g_sigma_cent221023->GetXaxis()->SetNdivisions(505);
   Graph_g_sigma_cent221023->GetXaxis()->SetLabelFont(42);
   Graph_g_sigma_cent221023->GetXaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent221023->GetXaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent221023->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent221023->GetXaxis()->SetTitleFont(42);
   Graph_g_sigma_cent221023->GetYaxis()->SetTitle("#bar{#sigma} / #bar{#sigma}^{1x1}");
   Graph_g_sigma_cent221023->GetYaxis()->SetNdivisions(505);
   Graph_g_sigma_cent221023->GetYaxis()->SetLabelFont(42);
   Graph_g_sigma_cent221023->GetYaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent221023->GetYaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent221023->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent221023->GetYaxis()->SetTitleFont(42);
   Graph_g_sigma_cent221023->GetZaxis()->SetLabelFont(42);
   Graph_g_sigma_cent221023->GetZaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent221023->GetZaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent221023->GetZaxis()->SetTitleOffset(1);
   Graph_g_sigma_cent221023->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_sigma_cent221023);
   
   gre->Draw("ap");
   
   TF1 *fit_sigma23 = new TF1("fit_sigma","x^[0]",0.5,170, TF1::EAddToList::kDefault);
   fit_sigma23->SetFillColor(19);
   fit_sigma23->SetFillStyle(0);
   fit_sigma23->SetMarkerStyle(20);
   fit_sigma23->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   fit_sigma23->SetLineColor(ci);
   fit_sigma23->SetLineStyle(2);
   fit_sigma23->SetLineWidth(2);
   fit_sigma23->GetXaxis()->SetLabelFont(42);
   fit_sigma23->GetXaxis()->SetLabelSize(0.05);
   fit_sigma23->GetXaxis()->SetTitleSize(0.05);
   fit_sigma23->GetXaxis()->SetTitleOffset(1.4);
   fit_sigma23->GetXaxis()->SetTitleFont(42);
   fit_sigma23->GetYaxis()->SetLabelFont(42);
   fit_sigma23->GetYaxis()->SetLabelSize(0.05);
   fit_sigma23->GetYaxis()->SetTitleSize(0.05);
   fit_sigma23->GetYaxis()->SetTitleOffset(1.4);
   fit_sigma23->GetYaxis()->SetTitleFont(42);
   fit_sigma23->SetParameter(0,0.5573405);
   fit_sigma23->SetParError(0,0);
   fit_sigma23->SetParLimits(0,0,0);
   fit_sigma23->Draw("SAME");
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
      tex = new TLatex(0.19,0.73,"44-46% Central");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.67,"k_{fit} = 0.56");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
