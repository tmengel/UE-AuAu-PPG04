#ifdef __CLING__
#pragma cling optimize(0)
#endif
void sigma_fit_cent32()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:29 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-3.540783,227.8704,20.06444);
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
   
   Double_t g_sigma_cent32_fx1033[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_sigma_cent32_fy1033[8] = { 1, 2.123946, 3.850256, 6.308416, 8.762079, 11.10372, 13.22546, 14.52629 };
   Double_t g_sigma_cent32_fex1033[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_sigma_cent32_fey1033[8] = { 0.001100457, 0.002449237, 0.004714753, 0.008449689, 0.01298446, 0.01834168, 0.0241093, 0.02869434 };
   TGraphErrors *gre = new TGraphErrors(8,g_sigma_cent32_fx1033,g_sigma_cent32_fy1033,g_sigma_cent32_fex1033,g_sigma_cent32_fey1033);
   gre->SetName("g_sigma_cent32");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_sigma_cent321033 = new TH1F("Graph_g_sigma_cent321033","Graph",100,0,185.8);
   Graph_g_sigma_cent321033->SetMinimum(0);
   Graph_g_sigma_cent321033->SetMaximum(18.88418);
   Graph_g_sigma_cent321033->SetDirectory(nullptr);
   Graph_g_sigma_cent321033->SetStats(0);
   Graph_g_sigma_cent321033->SetLineWidth(2);
   Graph_g_sigma_cent321033->SetMarkerStyle(20);
   Graph_g_sigma_cent321033->SetMarkerSize(1.2);
   Graph_g_sigma_cent321033->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_sigma_cent321033->GetXaxis()->SetRange(1,101);
   Graph_g_sigma_cent321033->GetXaxis()->SetNdivisions(505);
   Graph_g_sigma_cent321033->GetXaxis()->SetLabelFont(42);
   Graph_g_sigma_cent321033->GetXaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent321033->GetXaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent321033->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent321033->GetXaxis()->SetTitleFont(42);
   Graph_g_sigma_cent321033->GetYaxis()->SetTitle("#bar{#sigma} / #bar{#sigma}^{1x1}");
   Graph_g_sigma_cent321033->GetYaxis()->SetNdivisions(505);
   Graph_g_sigma_cent321033->GetYaxis()->SetLabelFont(42);
   Graph_g_sigma_cent321033->GetYaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent321033->GetYaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent321033->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent321033->GetYaxis()->SetTitleFont(42);
   Graph_g_sigma_cent321033->GetZaxis()->SetLabelFont(42);
   Graph_g_sigma_cent321033->GetZaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent321033->GetZaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent321033->GetZaxis()->SetTitleOffset(1);
   Graph_g_sigma_cent321033->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_sigma_cent321033);
   
   gre->Draw("ap");
   
   TF1 *fit_sigma33 = new TF1("fit_sigma","x^[0]",0.5,170, TF1::EAddToList::kDefault);
   fit_sigma33->SetFillColor(19);
   fit_sigma33->SetFillStyle(0);
   fit_sigma33->SetMarkerStyle(20);
   fit_sigma33->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   fit_sigma33->SetLineColor(ci);
   fit_sigma33->SetLineStyle(2);
   fit_sigma33->SetLineWidth(2);
   fit_sigma33->GetXaxis()->SetLabelFont(42);
   fit_sigma33->GetXaxis()->SetLabelSize(0.05);
   fit_sigma33->GetXaxis()->SetTitleSize(0.05);
   fit_sigma33->GetXaxis()->SetTitleOffset(1.4);
   fit_sigma33->GetXaxis()->SetTitleFont(42);
   fit_sigma33->GetYaxis()->SetLabelFont(42);
   fit_sigma33->GetYaxis()->SetLabelSize(0.05);
   fit_sigma33->GetYaxis()->SetTitleSize(0.05);
   fit_sigma33->GetYaxis()->SetTitleOffset(1.4);
   fit_sigma33->GetYaxis()->SetTitleFont(42);
   fit_sigma33->SetParameter(0,0.5341967);
   fit_sigma33->SetParError(0,0);
   fit_sigma33->SetParLimits(0,0,0);
   fit_sigma33->Draw("SAME");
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
      tex = new TLatex(0.19,0.73,"64-66% Central");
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
