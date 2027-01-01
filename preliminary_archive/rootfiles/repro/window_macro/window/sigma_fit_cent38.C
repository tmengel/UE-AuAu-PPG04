#ifdef __CLING__
#pragma cling optimize(0)
#endif
void sigma_fit_cent38()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:29 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-3.331052,227.8704,18.87596);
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
   
   Double_t g_sigma_cent38_fx1039[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_sigma_cent38_fy1039[8] = { 1, 2.090926, 3.743313, 6.060514, 8.351861, 10.52696, 12.47508, 13.66585 };
   Double_t g_sigma_cent38_fex1039[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_sigma_cent38_fey1039[8] = { 0.0009621555, 0.00214336, 0.004126892, 0.00741718, 0.01144712, 0.01627043, 0.02151893, 0.02582644 };
   TGraphErrors *gre = new TGraphErrors(8,g_sigma_cent38_fx1039,g_sigma_cent38_fy1039,g_sigma_cent38_fex1039,g_sigma_cent38_fey1039);
   gre->SetName("g_sigma_cent38");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_sigma_cent381039 = new TH1F("Graph_g_sigma_cent381039","Graph",100,0,185.8);
   Graph_g_sigma_cent381039->SetMinimum(0);
   Graph_g_sigma_cent381039->SetMaximum(17.76561);
   Graph_g_sigma_cent381039->SetDirectory(nullptr);
   Graph_g_sigma_cent381039->SetStats(0);
   Graph_g_sigma_cent381039->SetLineWidth(2);
   Graph_g_sigma_cent381039->SetMarkerStyle(20);
   Graph_g_sigma_cent381039->SetMarkerSize(1.2);
   Graph_g_sigma_cent381039->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_sigma_cent381039->GetXaxis()->SetRange(1,101);
   Graph_g_sigma_cent381039->GetXaxis()->SetNdivisions(505);
   Graph_g_sigma_cent381039->GetXaxis()->SetLabelFont(42);
   Graph_g_sigma_cent381039->GetXaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent381039->GetXaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent381039->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent381039->GetXaxis()->SetTitleFont(42);
   Graph_g_sigma_cent381039->GetYaxis()->SetTitle("#bar{#sigma} / #bar{#sigma}^{1x1}");
   Graph_g_sigma_cent381039->GetYaxis()->SetNdivisions(505);
   Graph_g_sigma_cent381039->GetYaxis()->SetLabelFont(42);
   Graph_g_sigma_cent381039->GetYaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent381039->GetYaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent381039->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent381039->GetYaxis()->SetTitleFont(42);
   Graph_g_sigma_cent381039->GetZaxis()->SetLabelFont(42);
   Graph_g_sigma_cent381039->GetZaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent381039->GetZaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent381039->GetZaxis()->SetTitleOffset(1);
   Graph_g_sigma_cent381039->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_sigma_cent381039);
   
   gre->Draw("ap");
   
   TF1 *fit_sigma39 = new TF1("fit_sigma","x^[0]",0.5,170, TF1::EAddToList::kDefault);
   fit_sigma39->SetFillColor(19);
   fit_sigma39->SetFillStyle(0);
   fit_sigma39->SetMarkerStyle(20);
   fit_sigma39->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   fit_sigma39->SetLineColor(ci);
   fit_sigma39->SetLineStyle(2);
   fit_sigma39->SetLineWidth(2);
   fit_sigma39->GetXaxis()->SetLabelFont(42);
   fit_sigma39->GetXaxis()->SetLabelSize(0.05);
   fit_sigma39->GetXaxis()->SetTitleSize(0.05);
   fit_sigma39->GetXaxis()->SetTitleOffset(1.4);
   fit_sigma39->GetXaxis()->SetTitleFont(42);
   fit_sigma39->GetYaxis()->SetLabelFont(42);
   fit_sigma39->GetYaxis()->SetLabelSize(0.05);
   fit_sigma39->GetYaxis()->SetTitleSize(0.05);
   fit_sigma39->GetYaxis()->SetTitleOffset(1.4);
   fit_sigma39->GetYaxis()->SetTitleFont(42);
   fit_sigma39->SetParameter(0,0.5226742);
   fit_sigma39->SetParError(0,0);
   fit_sigma39->SetParLimits(0,0,0);
   fit_sigma39->Draw("SAME");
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
      tex = new TLatex(0.19,0.73,"76-78% Central");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.67,"k_{fit} = 0.52");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
