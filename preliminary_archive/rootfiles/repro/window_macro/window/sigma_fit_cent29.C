#ifdef __CLING__
#pragma cling optimize(0)
#endif
void sigma_fit_cent29()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:29 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-3.668641,227.8704,20.78897);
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
   
   Double_t g_sigma_cent29_fx1030[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_sigma_cent29_fy1030[8] = { 1, 2.139992, 3.904584, 6.443315, 9.000828, 11.45491, 13.68621, 15.05083 };
   Double_t g_sigma_cent29_fex1030[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_sigma_cent29_fey1030[8] = { 0.001104487, 0.002461795, 0.004762729, 0.008623479, 0.01336994, 0.01902822, 0.02513703, 0.02990958 };
   TGraphErrors *gre = new TGraphErrors(8,g_sigma_cent29_fx1030,g_sigma_cent29_fy1030,g_sigma_cent29_fex1030,g_sigma_cent29_fey1030);
   gre->SetName("g_sigma_cent29");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_sigma_cent291030 = new TH1F("Graph_g_sigma_cent291030","Graph",100,0,185.8);
   Graph_g_sigma_cent291030->SetMinimum(0);
   Graph_g_sigma_cent291030->SetMaximum(19.56609);
   Graph_g_sigma_cent291030->SetDirectory(nullptr);
   Graph_g_sigma_cent291030->SetStats(0);
   Graph_g_sigma_cent291030->SetLineWidth(2);
   Graph_g_sigma_cent291030->SetMarkerStyle(20);
   Graph_g_sigma_cent291030->SetMarkerSize(1.2);
   Graph_g_sigma_cent291030->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_sigma_cent291030->GetXaxis()->SetRange(1,101);
   Graph_g_sigma_cent291030->GetXaxis()->SetNdivisions(505);
   Graph_g_sigma_cent291030->GetXaxis()->SetLabelFont(42);
   Graph_g_sigma_cent291030->GetXaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent291030->GetXaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent291030->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent291030->GetXaxis()->SetTitleFont(42);
   Graph_g_sigma_cent291030->GetYaxis()->SetTitle("#bar{#sigma} / #bar{#sigma}^{1x1}");
   Graph_g_sigma_cent291030->GetYaxis()->SetNdivisions(505);
   Graph_g_sigma_cent291030->GetYaxis()->SetLabelFont(42);
   Graph_g_sigma_cent291030->GetYaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent291030->GetYaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent291030->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent291030->GetYaxis()->SetTitleFont(42);
   Graph_g_sigma_cent291030->GetZaxis()->SetLabelFont(42);
   Graph_g_sigma_cent291030->GetZaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent291030->GetZaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent291030->GetZaxis()->SetTitleOffset(1);
   Graph_g_sigma_cent291030->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_sigma_cent291030);
   
   gre->Draw("ap");
   
   TF1 *fit_sigma30 = new TF1("fit_sigma","x^[0]",0.5,170, TF1::EAddToList::kDefault);
   fit_sigma30->SetFillColor(19);
   fit_sigma30->SetFillStyle(0);
   fit_sigma30->SetMarkerStyle(20);
   fit_sigma30->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   fit_sigma30->SetLineColor(ci);
   fit_sigma30->SetLineStyle(2);
   fit_sigma30->SetLineWidth(2);
   fit_sigma30->GetXaxis()->SetLabelFont(42);
   fit_sigma30->GetXaxis()->SetLabelSize(0.05);
   fit_sigma30->GetXaxis()->SetTitleSize(0.05);
   fit_sigma30->GetXaxis()->SetTitleOffset(1.4);
   fit_sigma30->GetXaxis()->SetTitleFont(42);
   fit_sigma30->GetYaxis()->SetLabelFont(42);
   fit_sigma30->GetYaxis()->SetLabelSize(0.05);
   fit_sigma30->GetYaxis()->SetTitleSize(0.05);
   fit_sigma30->GetYaxis()->SetTitleOffset(1.4);
   fit_sigma30->GetYaxis()->SetTitleFont(42);
   fit_sigma30->SetParameter(0,0.5408633);
   fit_sigma30->SetParError(0,0);
   fit_sigma30->SetParLimits(0,0,0);
   fit_sigma30->Draw("SAME");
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
      tex = new TLatex(0.19,0.73,"58-60% Central");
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
