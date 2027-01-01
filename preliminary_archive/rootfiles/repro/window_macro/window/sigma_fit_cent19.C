#ifdef __CLING__
#pragma cling optimize(0)
#endif
void sigma_fit_cent19()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:28 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-4.208441,227.8704,23.84783);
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
   
   Double_t g_sigma_cent19_fx1020[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_sigma_cent19_fy1020[8] = { 1, 2.182173, 4.063904, 6.883745, 9.843928, 12.78548, 15.5476, 17.2654 };
   Double_t g_sigma_cent19_fex1020[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_sigma_cent19_fey1020[8] = { 0.0009124766, 0.002070225, 0.004156932, 0.00806555, 0.01339509, 0.02009041, 0.02743954, 0.03317576 };
   TGraphErrors *gre = new TGraphErrors(8,g_sigma_cent19_fx1020,g_sigma_cent19_fy1020,g_sigma_cent19_fex1020,g_sigma_cent19_fey1020);
   gre->SetName("g_sigma_cent19");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_sigma_cent191020 = new TH1F("Graph_g_sigma_cent191020","Graph",100,0,185.8);
   Graph_g_sigma_cent191020->SetMinimum(0);
   Graph_g_sigma_cent191020->SetMaximum(22.44502);
   Graph_g_sigma_cent191020->SetDirectory(nullptr);
   Graph_g_sigma_cent191020->SetStats(0);
   Graph_g_sigma_cent191020->SetLineWidth(2);
   Graph_g_sigma_cent191020->SetMarkerStyle(20);
   Graph_g_sigma_cent191020->SetMarkerSize(1.2);
   Graph_g_sigma_cent191020->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_sigma_cent191020->GetXaxis()->SetRange(1,101);
   Graph_g_sigma_cent191020->GetXaxis()->SetNdivisions(505);
   Graph_g_sigma_cent191020->GetXaxis()->SetLabelFont(42);
   Graph_g_sigma_cent191020->GetXaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent191020->GetXaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent191020->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent191020->GetXaxis()->SetTitleFont(42);
   Graph_g_sigma_cent191020->GetYaxis()->SetTitle("#bar{#sigma} / #bar{#sigma}^{1x1}");
   Graph_g_sigma_cent191020->GetYaxis()->SetNdivisions(505);
   Graph_g_sigma_cent191020->GetYaxis()->SetLabelFont(42);
   Graph_g_sigma_cent191020->GetYaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent191020->GetYaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent191020->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent191020->GetYaxis()->SetTitleFont(42);
   Graph_g_sigma_cent191020->GetZaxis()->SetLabelFont(42);
   Graph_g_sigma_cent191020->GetZaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent191020->GetZaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent191020->GetZaxis()->SetTitleOffset(1);
   Graph_g_sigma_cent191020->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_sigma_cent191020);
   
   gre->Draw("ap");
   
   TF1 *fit_sigma20 = new TF1("fit_sigma","x^[0]",0.5,170, TF1::EAddToList::kDefault);
   fit_sigma20->SetFillColor(19);
   fit_sigma20->SetFillStyle(0);
   fit_sigma20->SetMarkerStyle(20);
   fit_sigma20->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   fit_sigma20->SetLineColor(ci);
   fit_sigma20->SetLineStyle(2);
   fit_sigma20->SetLineWidth(2);
   fit_sigma20->GetXaxis()->SetLabelFont(42);
   fit_sigma20->GetXaxis()->SetLabelSize(0.05);
   fit_sigma20->GetXaxis()->SetTitleSize(0.05);
   fit_sigma20->GetXaxis()->SetTitleOffset(1.4);
   fit_sigma20->GetXaxis()->SetTitleFont(42);
   fit_sigma20->GetYaxis()->SetLabelFont(42);
   fit_sigma20->GetYaxis()->SetLabelSize(0.05);
   fit_sigma20->GetYaxis()->SetTitleSize(0.05);
   fit_sigma20->GetYaxis()->SetTitleOffset(1.4);
   fit_sigma20->GetYaxis()->SetTitleFont(42);
   fit_sigma20->SetParameter(0,0.5639465);
   fit_sigma20->SetParError(0,0);
   fit_sigma20->SetParLimits(0,0,0);
   fit_sigma20->Draw("SAME");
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
      tex = new TLatex(0.19,0.73,"38-40% Central");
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
