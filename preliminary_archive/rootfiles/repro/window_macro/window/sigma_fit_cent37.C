#ifdef __CLING__
#pragma cling optimize(0)
#endif
void sigma_fit_cent37()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:29 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-3.356057,227.8704,19.01766);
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
   
   Double_t g_sigma_cent37_fx1038[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_sigma_cent37_fy1038[8] = { 1, 2.095827, 3.758562, 6.09508, 8.406192, 10.603, 12.56995, 13.76844 };
   Double_t g_sigma_cent37_fex1038[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_sigma_cent37_fey1038[8] = { 0.000995482, 0.002213202, 0.004248032, 0.007613955, 0.01173473, 0.01662088, 0.02193862, 0.02623478 };
   TGraphErrors *gre = new TGraphErrors(8,g_sigma_cent37_fx1038,g_sigma_cent37_fy1038,g_sigma_cent37_fex1038,g_sigma_cent37_fey1038);
   gre->SetName("g_sigma_cent37");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_sigma_cent371038 = new TH1F("Graph_g_sigma_cent371038","Graph",100,0,185.8);
   Graph_g_sigma_cent371038->SetMinimum(0);
   Graph_g_sigma_cent371038->SetMaximum(17.89897);
   Graph_g_sigma_cent371038->SetDirectory(nullptr);
   Graph_g_sigma_cent371038->SetStats(0);
   Graph_g_sigma_cent371038->SetLineWidth(2);
   Graph_g_sigma_cent371038->SetMarkerStyle(20);
   Graph_g_sigma_cent371038->SetMarkerSize(1.2);
   Graph_g_sigma_cent371038->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_sigma_cent371038->GetXaxis()->SetRange(1,101);
   Graph_g_sigma_cent371038->GetXaxis()->SetNdivisions(505);
   Graph_g_sigma_cent371038->GetXaxis()->SetLabelFont(42);
   Graph_g_sigma_cent371038->GetXaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent371038->GetXaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent371038->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent371038->GetXaxis()->SetTitleFont(42);
   Graph_g_sigma_cent371038->GetYaxis()->SetTitle("#bar{#sigma} / #bar{#sigma}^{1x1}");
   Graph_g_sigma_cent371038->GetYaxis()->SetNdivisions(505);
   Graph_g_sigma_cent371038->GetYaxis()->SetLabelFont(42);
   Graph_g_sigma_cent371038->GetYaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent371038->GetYaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent371038->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent371038->GetYaxis()->SetTitleFont(42);
   Graph_g_sigma_cent371038->GetZaxis()->SetLabelFont(42);
   Graph_g_sigma_cent371038->GetZaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent371038->GetZaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent371038->GetZaxis()->SetTitleOffset(1);
   Graph_g_sigma_cent371038->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_sigma_cent371038);
   
   gre->Draw("ap");
   
   TF1 *fit_sigma38 = new TF1("fit_sigma","x^[0]",0.5,170, TF1::EAddToList::kDefault);
   fit_sigma38->SetFillColor(19);
   fit_sigma38->SetFillStyle(0);
   fit_sigma38->SetMarkerStyle(20);
   fit_sigma38->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   fit_sigma38->SetLineColor(ci);
   fit_sigma38->SetLineStyle(2);
   fit_sigma38->SetLineWidth(2);
   fit_sigma38->GetXaxis()->SetLabelFont(42);
   fit_sigma38->GetXaxis()->SetLabelSize(0.05);
   fit_sigma38->GetXaxis()->SetTitleSize(0.05);
   fit_sigma38->GetXaxis()->SetTitleOffset(1.4);
   fit_sigma38->GetXaxis()->SetTitleFont(42);
   fit_sigma38->GetYaxis()->SetLabelFont(42);
   fit_sigma38->GetYaxis()->SetLabelSize(0.05);
   fit_sigma38->GetYaxis()->SetTitleSize(0.05);
   fit_sigma38->GetYaxis()->SetTitleOffset(1.4);
   fit_sigma38->GetYaxis()->SetTitleFont(42);
   fit_sigma38->SetParameter(0,0.5241762);
   fit_sigma38->SetParError(0,0);
   fit_sigma38->SetParLimits(0,0,0);
   fit_sigma38->Draw("SAME");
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
      tex = new TLatex(0.19,0.73,"74-76% Central");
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
