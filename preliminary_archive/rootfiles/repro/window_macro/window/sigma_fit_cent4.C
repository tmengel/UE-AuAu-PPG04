#ifdef __CLING__
#pragma cling optimize(0)
#endif
void sigma_fit_cent4()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:27 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-4.34442,227.8704,24.61838);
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
   
   Double_t g_sigma_cent4_fx1005[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_sigma_cent4_fy1005[8] = { 1, 2.201709, 4.134387, 7.055938, 10.12716, 13.17638, 16.04812, 17.82326 };
   Double_t g_sigma_cent4_fex1005[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_sigma_cent4_fey1005[8] = { 0.0005716778, 0.001317704, 0.002785126, 0.005907243, 0.01059655, 0.01685726, 0.02391693, 0.02960572 };
   TGraphErrors *gre = new TGraphErrors(8,g_sigma_cent4_fx1005,g_sigma_cent4_fy1005,g_sigma_cent4_fex1005,g_sigma_cent4_fey1005);
   gre->SetName("g_sigma_cent4");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_sigma_cent41005 = new TH1F("Graph_g_sigma_cent41005","Graph",100,0,185.8);
   Graph_g_sigma_cent41005->SetMinimum(0);
   Graph_g_sigma_cent41005->SetMaximum(23.17024);
   Graph_g_sigma_cent41005->SetDirectory(nullptr);
   Graph_g_sigma_cent41005->SetStats(0);
   Graph_g_sigma_cent41005->SetLineWidth(2);
   Graph_g_sigma_cent41005->SetMarkerStyle(20);
   Graph_g_sigma_cent41005->SetMarkerSize(1.2);
   Graph_g_sigma_cent41005->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_sigma_cent41005->GetXaxis()->SetRange(1,101);
   Graph_g_sigma_cent41005->GetXaxis()->SetNdivisions(505);
   Graph_g_sigma_cent41005->GetXaxis()->SetLabelFont(42);
   Graph_g_sigma_cent41005->GetXaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent41005->GetXaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent41005->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent41005->GetXaxis()->SetTitleFont(42);
   Graph_g_sigma_cent41005->GetYaxis()->SetTitle("#bar{#sigma} / #bar{#sigma}^{1x1}");
   Graph_g_sigma_cent41005->GetYaxis()->SetNdivisions(505);
   Graph_g_sigma_cent41005->GetYaxis()->SetLabelFont(42);
   Graph_g_sigma_cent41005->GetYaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent41005->GetYaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent41005->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent41005->GetYaxis()->SetTitleFont(42);
   Graph_g_sigma_cent41005->GetZaxis()->SetLabelFont(42);
   Graph_g_sigma_cent41005->GetZaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent41005->GetZaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent41005->GetZaxis()->SetTitleOffset(1);
   Graph_g_sigma_cent41005->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_sigma_cent41005);
   
   gre->Draw("ap");
   
   TF1 *fit_sigma5 = new TF1("fit_sigma","x^[0]",0.5,170, TF1::EAddToList::kDefault);
   fit_sigma5->SetFillColor(19);
   fit_sigma5->SetFillStyle(0);
   fit_sigma5->SetMarkerStyle(20);
   fit_sigma5->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   fit_sigma5->SetLineColor(ci);
   fit_sigma5->SetLineStyle(2);
   fit_sigma5->SetLineWidth(2);
   fit_sigma5->GetXaxis()->SetLabelFont(42);
   fit_sigma5->GetXaxis()->SetLabelSize(0.05);
   fit_sigma5->GetXaxis()->SetTitleSize(0.05);
   fit_sigma5->GetXaxis()->SetTitleOffset(1.4);
   fit_sigma5->GetXaxis()->SetTitleFont(42);
   fit_sigma5->GetYaxis()->SetLabelFont(42);
   fit_sigma5->GetYaxis()->SetLabelSize(0.05);
   fit_sigma5->GetYaxis()->SetTitleSize(0.05);
   fit_sigma5->GetYaxis()->SetTitleOffset(1.4);
   fit_sigma5->GetYaxis()->SetTitleFont(42);
   fit_sigma5->SetParameter(0,0.5711061);
   fit_sigma5->SetParError(0,0);
   fit_sigma5->SetParLimits(0,0,0);
   fit_sigma5->Draw("SAME");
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
      tex = new TLatex(0.19,0.73,"8-10% Central");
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
