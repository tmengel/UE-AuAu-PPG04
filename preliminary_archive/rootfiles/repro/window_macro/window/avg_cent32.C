#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avg_cent32()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:31 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-1.855587,227.8704,10.51499);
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
   
   Double_t g_avg_et_cent32_fx1073[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et_cent32_fy1073[8] = { 0.04694704, 0.1850113, 0.5500281, 1.363848, 2.530715, 4.050245, 5.940659, 7.612663 };
   Double_t g_avg_et_cent32_fex1073[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et_cent32_fey1073[8] = { 0.000104565, 0.0004165141, 0.001251793, 0.003149346, 0.005930588, 0.009623121, 0.01417749, 0.01829947 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et_cent32_fx1073,g_avg_et_cent32_fy1073,g_avg_et_cent32_fex1073,g_avg_et_cent32_fey1073);
   gre->SetName("g_avg_et_cent32");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et_cent321073 = new TH1F("Graph_g_avg_et_cent321073","Graph",100,0,185.8);
   Graph_g_avg_et_cent321073->SetMinimum(0);
   Graph_g_avg_et_cent321073->SetMaximum(9.896462);
   Graph_g_avg_et_cent321073->SetDirectory(nullptr);
   Graph_g_avg_et_cent321073->SetStats(0);
   Graph_g_avg_et_cent321073->SetLineWidth(2);
   Graph_g_avg_et_cent321073->SetMarkerStyle(20);
   Graph_g_avg_et_cent321073->SetMarkerSize(1.2);
   Graph_g_avg_et_cent321073->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et_cent321073->GetXaxis()->SetRange(1,101);
   Graph_g_avg_et_cent321073->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent321073->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent321073->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent321073->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent321073->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent321073->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent321073->GetYaxis()->SetTitle("#bar{#LT E_{T} #GT} [GeV]");
   Graph_g_avg_et_cent321073->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent321073->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent321073->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent321073->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent321073->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent321073->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent321073->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent321073->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent321073->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent321073->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et_cent321073->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et_cent321073);
   
   gre->Draw("ap");
   TLatex *   tex = new TLatex(0.19,0.85,"#it{#bf{sPHENIX}} Preliminary");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.8,"Au+Au#kern[0.05]{#sqrt{s_{NN}} = 200 GeV}");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.75,"64-66%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
