#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avg_cent29()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:31 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-2.765933,227.8704,15.67362);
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
   
   Double_t g_avg_et_cent29_fx1070[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et_cent29_fy1070[8] = { 0.06974313, 0.2751264, 0.8183743, 2.029705, 3.768212, 6.034697, 8.849569, 11.34742 };
   Double_t g_avg_et_cent29_fex1070[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et_cent29_fey1070[8] = { 0.0001299922, 0.0005183318, 0.001561148, 0.003917729, 0.007377496, 0.01196427, 0.01763837, 0.02278866 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et_cent29_fx1070,g_avg_et_cent29_fy1070,g_avg_et_cent29_fex1070,g_avg_et_cent29_fey1070);
   gre->SetName("g_avg_et_cent29");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et_cent291070 = new TH1F("Graph_g_avg_et_cent291070","Graph",100,0,185.8);
   Graph_g_avg_et_cent291070->SetMinimum(0);
   Graph_g_avg_et_cent291070->SetMaximum(14.75164);
   Graph_g_avg_et_cent291070->SetDirectory(nullptr);
   Graph_g_avg_et_cent291070->SetStats(0);
   Graph_g_avg_et_cent291070->SetLineWidth(2);
   Graph_g_avg_et_cent291070->SetMarkerStyle(20);
   Graph_g_avg_et_cent291070->SetMarkerSize(1.2);
   Graph_g_avg_et_cent291070->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et_cent291070->GetXaxis()->SetRange(1,101);
   Graph_g_avg_et_cent291070->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent291070->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent291070->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent291070->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent291070->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent291070->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent291070->GetYaxis()->SetTitle("#bar{#LT E_{T} #GT} [GeV]");
   Graph_g_avg_et_cent291070->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent291070->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent291070->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent291070->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent291070->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent291070->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent291070->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent291070->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent291070->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent291070->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et_cent291070->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et_cent291070);
   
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
      tex = new TLatex(0.19,0.75,"58-60%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
